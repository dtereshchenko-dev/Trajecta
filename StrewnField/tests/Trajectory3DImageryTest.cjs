const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const three = require('../output/web/vendor/three/three.min.js');
const trajectory = require('../output/web/trajectory.js');

const script = fs.readFileSync(path.join(__dirname, '../output/web/trajectory-3d.js'), 'utf8');
const model = {
  profile: { latitude: 49, longitude: 0.6, east: 1, north: 0, hasHeading: true,
    xmin: 0, xmax: 60, ymin: 0, ymax: 100 },
  tracks: [{ generation: 0, rows: [
    [0, 100, 1, 0, 0, 49, 0.6],
    [10, 0, 1, 0, 0, 49, 0.8],
  ] }],
  markers: [], lo: 0, hi: 1,
};

function createHarness(imageryUrl = 'https://example.test/{z}/{y}/{x}', terrain = null) {
  const timers = new Map(), events = new Map(), requests = [], pending = [];
  let timerId = 0, mode = 'failure', partialFailed = false, scene = null, camera = null;
  class Renderer {
    capabilities = { getMaxAnisotropy: () => 8 };
    setPixelRatio() {}
    setClearColor() {}
    clear() {}
    getSize(size) { return size.set(this.width || 0, this.height || 0); }
    setSize(width, height) { this.width = width; this.height = height; }
    render(value, view) { scene = value; camera = view; }
  }
  class Image {
    aborted = false;
    removeAttribute(name) { if (name === 'src') this.aborted = true; }
    set src(url) {
      requests.push(url);
      const success = this.onload, failure = this.onerror;
      if (mode === 'pending' || (mode === 'hanging' && !partialFailed && (partialFailed = true))) {
        pending.push({ success: () => success(), failure, image: this });
      } else if (mode === 'failure' || (mode === 'partial' && !partialFailed)) {
        partialFailed = true;
        failure();
      } else {
        success();
      }
    }
  }
  const canvas = {
    clientWidth: 800, clientHeight: 600,
    addEventListener: (name, handler) => events.set(name, handler),
    getBoundingClientRect: () => ({ left: 0, top: 0, width: 800, height: 600 }),
    classList: { add() {}, remove() {} },
    setPointerCapture() {}, hasPointerCapture: () => false,
  };
  const context = {
    THREE: { ...three, WebGLRenderer: Renderer }, Image,
    StrewnTrajectory: trajectory,
    document: { createElement: () => ({ getContext: () => ({
      measureText: (text) => ({ width: text.length * 20 }), fillText() {},
    }) }) },
    setTimeout: (fn, delay) => { const id = ++timerId; timers.set(id, { fn, delay }); return id; },
    clearTimeout: (id) => timers.delete(id),
    console,
  };
  vm.runInNewContext(script, context);
  const view = context.StrewnSpaceView.create(canvas, { palette: () => [0, 0, 0], onSelect() {}, imageryUrl, terrain });
  async function runTimer(delay) {
    const entry = [...timers.entries()].find(([, timer]) => timer.delay === delay);
    assert.ok(entry, `Expected timer with delay ${delay}; got ${[...timers.values()].map((t) => t.delay)}`);
    timers.delete(entry[0]);
    entry[1].fn();
    for (let i = 0; i < 8; i++) await Promise.resolve();
  }
  return {
    view, requests, timers, events, pending, runTimer, scene: () => scene, camera: () => camera,
    setMode: (value) => { mode = value; partialFailed = false; },
  };
}

(async () => {
  const h = createHarness();
  h.view.setModel(model);
  h.view.render([], 0);
  await h.runTimer(200);
  assert.ok(h.requests.length > 1, 'The fixture must request several online tiles');
  assert.ok([...h.timers.values()].some((timer) => timer.delay === 1000), 'A failed load must retry');
  const firstCount = h.requests.length;
  await h.runTimer(200);
  assert.equal(h.requests.length, firstCount, 'Rendering must not bypass retry backoff');
  await h.runTimer(1000);
  await h.runTimer(200);
  assert.ok([...h.timers.values()].some((timer) => timer.delay === 2000), 'Repeated failures must back off');
  h.setMode('success');
  await h.runTimer(2000);
  await h.runTimer(200);
  const recoveredCount = h.requests.length;
  assert.ok(recoveredCount > firstCount, 'The same zoom level must retry after recovery');
  await h.runTimer(200);
  assert.equal(h.requests.length, recoveredCount, 'Successful tiles must not reload on every render');
  h.view.setModel(null);
  assert.equal(h.timers.size, 0);

  const partial = createHarness();
  partial.setMode('partial');
  partial.view.setModel(model);
  partial.view.render([], 0);
  await partial.runTimer(200);
  assert.ok(partial.requests.length > 1);
  assert.ok([...partial.timers.values()].some((timer) => timer.delay === 1000),
    'A partially loaded set must retry');
  const partialCount = partial.requests.length;
  partial.setMode('success');
  await partial.runTimer(1000);
  await partial.runTimer(200);
  assert.equal(partial.requests.length, partialCount + 1, 'Only the failed tile should be requested again');
  partial.view.setModel(null);
  assert.equal(partial.timers.size, 0, 'Closing the view must cancel pending timers');

  const hanging = createHarness();
  hanging.setMode('hanging');
  hanging.view.setModel(model);
  hanging.view.render([], 0);
  await hanging.runTimer(200);
  assert.equal(hanging.pending.length, 1, 'The fixture must leave one image unresolved');
  const loadedGroups = hanging.scene().children[0].children.filter((item) => item.isGroup && item.children.length);
  assert.ok(loadedGroups.some((group) => group.visible), 'Successful tiles must be visible before the timeout');
  assert.ok([...hanging.timers.values()].some((timer) => timer.delay === 15000), 'A hanging image must have a timeout');
  const hangingCount = hanging.requests.length;
  await hanging.runTimer(15000);
  assert.ok(hanging.pending[0].image.aborted, 'The timed-out image request must be cancelled');
  assert.ok([...hanging.timers.values()].some((timer) => timer.delay === 1000), 'A timed-out image must retry');
  const tileCount = () => {
    let count = 0;
    hanging.scene().traverse((item) => { if (item.userData.tileKey) count++; });
    return count;
  };
  const beforeLateResponse = tileCount();
  hanging.pending[0].success();
  assert.equal(tileCount(), beforeLateResponse, 'A late response must not add a duplicate tile');
  hanging.setMode('success');
  await hanging.runTimer(1000);
  await hanging.runTimer(200);
  assert.equal(hanging.requests.length, hangingCount + 1, 'Only the timed-out tile should be requested again');
  hanging.view.setModel(null);
  assert.equal(hanging.timers.size, 0);

  const switching = createHarness();
  switching.setMode('hanging');
  switching.view.setModel(model);
  switching.view.render([], 0);
  await switching.runTimer(200);
  const oldImage = switching.pending[0];
  switching.setMode('success');
  switching.events.get('wheel')({ deltaY: -3000, deltaMode: 0, clientX: 400, clientY: 470, preventDefault() {} });
  await switching.runTimer(200);
  assert.ok(oldImage.image.aborted, 'Changing zoom must cancel pending images from the old selection');
  assert.ok(![...switching.timers.values()].some((timer) => timer.delay === 15000),
    'Changing zoom must cancel old request timeouts');
  oldImage.success();
  await Promise.resolve();
  switching.view.setModel(null);
  assert.equal(switching.timers.size, 0);

  const stale = createHarness();
  stale.setMode('pending');
  stale.view.setModel(model);
  stale.view.render([], 0);
  await stale.runTimer(200);
  assert.ok(stale.pending.length > 0);
  stale.view.setModel(null);
  assert.ok(stale.pending.every((request) => request.image.aborted), 'Closing must cancel pending image requests');
  for (const request of stale.pending) request.success();
  for (let i = 0; i < 8; i++) await Promise.resolve();
  assert.equal(stale.timers.size, 0, 'Late responses must not restart a cleared view');

  const offline = createHarness(null);
  offline.view.setModel(model);
  offline.view.render([], 0);
  assert.equal(offline.requests.length, 0, 'Offline reports must not request online imagery');
  assert.equal(offline.timers.size, 0);
  const detail = createHarness();
  detail.setMode('success');
  detail.view.setModel(model);
  detail.view.render([], 0);
  await detail.runTimer(200);
  const initialLevel = Math.max(...detail.requests.map((url) => Number(url.split('/').at(-3))));
  detail.events.get('wheel')({ deltaY: -5500, deltaMode: 0, clientX: 400, clientY: 470, preventDefault() {} });
  await detail.runTimer(200);
  const zoomedLevel = Math.max(...detail.requests.map((url) => Number(url.split('/').at(-3))));
  assert.ok(zoomedLevel > 15 && zoomedLevel > initialLevel,
    `Zoom must request detailed imagery beyond level 15: initial=${initialLevel}, zoomed=${zoomedLevel}`);
  assert.ok(zoomedLevel <= 19, 'Requests must respect the main map native imagery level');
  const zoomedCount = detail.requests.length;
  detail.events.get('pointerdown')({ button: 0, pointerId: 1, clientX: 400, clientY: 470 });
  detail.events.get('pointermove')({ pointerId: 1, clientX: 100, clientY: 470 });
  detail.events.get('pointerup')({ pointerId: 1, type: 'pointerup' });
  await detail.runTimer(200);
  assert.ok(detail.requests.length > zoomedCount, 'Panning must load imagery for the newly visible area');
  detail.view.setModel(null);
  const levelAtZoom = async (heights) => {
    const h = createHarness(undefined, { latitudes_deg: [48, 51], longitudes_deg: [0, 2],
      heights_wgs84_m: heights });
    h.setMode('success'); h.view.setModel(model); h.view.render([], 0);
    await h.runTimer(200);
    h.events.get('wheel')({ deltaY: -5500, deltaMode: 0, clientX: 400, clientY: 470, preventDefault() {} });
    await h.runTimer(200);
    const level = Math.max(...h.requests.map((url) => Number(url.split('/').at(-3))));
    h.view.setModel(null);
    return level;
  };
  const flatLevel = await levelAtZoom([0, 0, 0, 0]);
  const mountainLevel = await levelAtZoom([0, 0, 0, 5000]);
  assert.ok(mountainLevel >= flatLevel,
    `Terrain elsewhere must not lower visible detail: flat=${flatLevel}, mountains=${mountainLevel}`);
  const mountainTerrain = { latitudes_deg: [48, 51], longitudes_deg: [0, 2],
    heights_wgs84_m: [0, 0, 0, 5000] };
  const coverage = createHarness(undefined, mountainTerrain);
  coverage.setMode('success'); coverage.view.setModel(model); coverage.view.render([], 0);
  await coverage.runTimer(200);
  coverage.events.get('wheel')({ deltaY: -4000, deltaMode: 0, clientX: 400, clientY: 470, preventDefault() {} });
  await coverage.runTimer(200);
  function checkCoverage() {
    const scene = coverage.scene(), camera = coverage.camera(), keys = new Set();
    let ground = null;
    scene.updateMatrixWorld(true);
    scene.traverse((item) => {
      if (item.userData.tileKey) keys.add(item.userData.tileKey);
      if (item.isMesh && item.material.type === 'MeshLambertMaterial') ground = item;
    });
    assert.ok(ground && keys.size, 'A visible terrain and its online tiles are required');
    const level = Number([...keys][0].split('/')[0]), n = 2 ** level,
      cross = model.tracks.flatMap((track) => track.rows.map((row) => trajectory.projectSpace(model.profile, row).z)),
      crossMin = Math.min(...cross), crossMax = Math.max(...cross),
      zSpan = Math.max(.1, (crossMax - crossMin) * 1.08,
        (model.profile.xmax - model.profile.xmin) * .3, (model.profile.ymax - model.profile.ymin) * .08),
      zOrigin = (crossMin + crossMax - zSpan) / 2,
      scale = 100 / Math.max(model.profile.xmax - model.profile.xmin, model.profile.ymax - model.profile.ymin, zSpan),
      ray = new three.Raycaster();
    let visibleSamples = 0;
    for (const x of [-.8, -.4, 0, .4, .8]) for (const y of [-.8, -.4, 0, .4, .8]) {
      ray.setFromCamera(new three.Vector2(x, y), camera);
      const hit = ray.intersectObject(ground)[0];
      if (!hit) continue;
      const geo = trajectory.unprojectSpace(model.profile, hit.point.x / scale + model.profile.xmin,
        hit.point.z / scale + zOrigin),
        tileX = Math.floor((geo.longitude / 180 + 1) / 2 * n),
        tileY = Math.floor((1 - Math.asinh(Math.tan(geo.latitude * Math.PI / 180)) / Math.PI) / 2 * n);
      assert.ok(keys.has(`${level}/${tileX}/${tileY}`), 'Every sampled visible terrain point must have a tile');
      visibleSamples++;
    }
    assert.ok(visibleSamples > 5, `Expected visible terrain samples, got ${visibleSamples}`);
  }
  checkCoverage();
  coverage.events.get('pointerdown')({ button: 0, pointerId: 1, clientX: 400, clientY: 300 });
  coverage.events.get('pointermove')({ pointerId: 1, clientX: 200, clientY: 300 });
  coverage.events.get('pointerup')({ pointerId: 1, type: 'pointerup' });
  await coverage.runTimer(200);
  checkCoverage();
  coverage.view.setModel(null);
  console.log('3D imagery detail, pan, retries, backoff, cancellation and offline mode passed.');
})().catch((error) => { console.error(error); process.exitCode = 1; });
