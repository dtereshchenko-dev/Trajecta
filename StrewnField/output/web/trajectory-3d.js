(function (root) {
  'use strict';

  function ticks(min, max, count) {
    const raw = (max - min) / count,
      base = 10 ** Math.floor(Math.log10(raw)),
      scaled = raw / base,
      step = (scaled <= 1 ? 1 : scaled <= 2 ? 2 : scaled <= 5 ? 5 : 10) * base,
      digits = Math.max(0, -Math.floor(Math.log10(step))),
      result = [];
    for (let i = Math.ceil(min / step); i * step <= max; i++)
      result.push({ value: i * step, text: (i * step).toFixed(digits) });
    return result;
  }

  function create(canvas, { palette, onSelect, tiles = [], imageryUrl = null, terrain = null }) {
    const pixelRatio = Math.min(2, root.devicePixelRatio || 1);
    const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, preserveDrawingBuffer: true });
    renderer.setPixelRatio(pixelRatio);
    renderer.setClearColor(0x101415);
    const scene = new THREE.Scene(),
      camera = new THREE.OrthographicCamera(-1, 1, 1, -1, 0.01, 1000),
      content = new THREE.Group(),
      target = new THREE.Vector3(50, 35, 12),
      size = new THREE.Vector2();
    scene.add(content);
    scene.add(new THREE.HemisphereLight(0xffffff, 0x48564d, 1.3));
    const sunlight = new THREE.DirectionalLight(0xffffff, 1.2);
    sunlight.position.set(-40, 100, 60);
    scene.add(sunlight);
    camera.position.set(-55, 100, 190);
    camera.lookAt(target);
    camera.updateMatrixWorld();
    const basePosition = camera.position.clone(),
      baseView = camera.matrixWorldInverse.clone(),
      cameraRight = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 0),
      cameraUp = new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld, 1);
    let model = null, geometry = null, particles = [], points = null, markers = [], labels = [];
    let zoom = 1, panX = 0, panY = 0, half = 1, currentTime = 0, drag = null, revision = 0;
    let imageryTimer = null, imageryRetryTimer = null, imagerySelection = null, onlineGroup = null, imagerySerial = 0;
    let imageryRetryDelay = 1000;
    let imageryBatch = null;
    let terrainChunks = null;
    const pendingImages = new Set();

    function point(row) {
      const p = StrewnTrajectory.projectSpace(model.profile, row);
      return new THREE.Vector3(
        (p.x - geometry.xmin) * geometry.scale,
        (p.y - geometry.ymin) * geometry.scale,
        (p.z - geometry.zmin) * geometry.scale,
      );
    }
    function line(vertices, color, opacity = 1) {
      return new THREE.Line(
        new THREE.BufferGeometry().setFromPoints(vertices),
        new THREE.LineBasicMaterial({ color, transparent: opacity < 1, opacity, depthWrite: opacity === 1 }),
      );
    }
    function primaryLine(vertices) {
      const direction = new THREE.Vector3().subVectors(basePosition, target).normalize(), triangles = [];
      for (let i = 1; i < vertices.length; i++) {
        const a = vertices[i - 1], b = vertices[i];
        const normal = new THREE.Vector3().subVectors(b, a).cross(direction).normalize().multiplyScalar(0.2);
        const corners = [a.clone().add(normal), a.clone().sub(normal), b.clone().add(normal), b.clone().sub(normal)];
        for (const index of [0, 1, 2, 1, 3, 2]) triangles.push(...corners[index].toArray());
      }
      const buffer = new THREE.BufferGeometry();
      buffer.setAttribute('position', new THREE.Float32BufferAttribute(triangles, 3));
      return new THREE.Mesh(buffer, new THREE.MeshBasicMaterial({ color: 0xfff2bc, side: THREE.DoubleSide }));
    }
    function label(text, position, leftAligned = false) {
      const image = document.createElement('canvas');
      const ctx = image.getContext('2d');
      ctx.font = '40px Arial';
      image.width = Math.ceil(ctx.measureText(text).width + 12);
      image.height = 64;
      ctx.font = '40px Arial';
      ctx.fillStyle = '#9daead';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
      ctx.fillText(text, image.width / 2, 32);
      const sprite = new THREE.Sprite(new THREE.SpriteMaterial({
        map: new THREE.CanvasTexture(image), transparent: true, depthTest: false, depthWrite: false,
      }));
      sprite.position.copy(position);
      if (leftAligned) sprite.center.x = 0;
      sprite.userData.aspect = image.width / image.height;
      sprite.renderOrder = 2;
      labels.push(sprite);
      return sprite;
    }
    function clear() {
      revision++;
      imagerySerial++;
      if (imageryTimer !== null) clearTimeout(imageryTimer);
      if (imageryRetryTimer !== null) clearTimeout(imageryRetryTimer);
      imageryTimer = null;
      imageryRetryTimer = null;
      imageryRetryDelay = 1000;
      imagerySelection = null;
      for (const cancel of [...pendingImages]) cancel();
      imageryBatch = null;
      onlineGroup = null;
      terrainChunks = null;
      content.traverse((item) => {
        item.geometry?.dispose();
        if (item.material) {
          item.material.map?.dispose();
          item.material.dispose();
        }
      });
      content.clear();
      points = null;
      markers = [];
      labels = [];
      renderer.clear();
    }
    function clip(polygon, axis, limit, lower) {
      const result = [];
      for (let i = 0; i < polygon.length; i++) {
        const a = polygon[i], b = polygon[(i + 1) % polygon.length],
          insideA = lower ? a[axis] >= limit : a[axis] <= limit,
          insideB = lower ? b[axis] >= limit : b[axis] <= limit;
        if (insideA) result.push(a);
        if (insideA !== insideB) {
          const f = (limit - a[axis]) / (b[axis] - a[axis]), p = {};
          for (const key of Object.keys(a)) p[key] = a[key] + (b[key] - a[key]) * f;
          result.push(p);
        }
      }
      return result;
    }
    function clippedSurface(polygon) {
      if (terrain) {
        for (const [axis, values] of [['lat', terrain.latitudes_deg], ['lon', terrain.longitudes_deg]]) {
          if (values.length > 1) {
            polygon = clip(polygon, axis, values[0], true);
            polygon = clip(polygon, axis, values.at(-1), false);
          }
        }
      }
      polygon = clip(polygon, 'x', 0, true);
      polygon = clip(polygon, 'x', geometry.width, false);
      polygon = clip(polygon, 'z', 0, true);
      return clip(polygon, 'z', geometry.depth, false);
    }
    function surfaceHeight(p) {
      const metres = terrain ? StrewnTrajectory.terrainHeight(terrain, p.lat, p.lon) : 0;
      return metres === null ? null : (metres / 1000 - geometry.ymin) * geometry.scale;
    }
    function addTerrain() {
      if (!terrain) return;
      const vertices = [], chunks = new Map(), latitudes = terrain.latitudes_deg, longitudes = terrain.longitudes_deg,
        latStep = latitudes.length > 1 ? (latitudes[1] - latitudes[0]) * 111.2 : Infinity,
        lonStep = longitudes.length > 1 ? (longitudes[1] - longitudes[0]) * 111.2 *
          Math.max(0.01, Math.cos(model.profile.latitude * Math.PI / 180)) : Infinity,
        step = Math.min(latStep, lonStep),
        count = (span, minimum) => Number.isFinite(step) ? Math.min(256, Math.max(minimum, Math.ceil(2 * span / step))) : 1,
        xCount = count(geometry.dx, 80), zCount = count(geometry.dz, 40), boundPoint = new THREE.Vector3();
      const vertex = (x, z) => {
        const geo = StrewnTrajectory.unprojectSpace(model.profile,
          geometry.xmin + x / geometry.scale, geometry.zmin + z / geometry.scale);
        return { x, z, lat: geo.latitude, lon: geo.longitude };
      };
      for (let i = 0; i < xCount; i++) for (let j = 0; j < zCount; j++) {
        const start = vertices.length;
        const x0 = i * geometry.width / xCount, x1 = (i + 1) * geometry.width / xCount,
          z0 = j * geometry.depth / zCount, z1 = (j + 1) * geometry.depth / zCount,
          a = vertex(x0, z0), b = vertex(x1, z0), c = vertex(x0, z1), d = vertex(x1, z1);
        for (const triangle of [[a, b, c], [b, d, c]]) {
          const polygon = clippedSurface(triangle);
          for (let k = 1; k + 1 < polygon.length; k++) {
            const points = [polygon[0], polygon[k], polygon[k + 1]], heights = points.map(surfaceHeight);
            if (heights.some((height) => height === null)) continue;
            points.forEach((point, index) => vertices.push(point.x, heights[index], point.z));
          }
        }
        if (vertices.length > start) {
          const key = `${Math.floor(i / 16)}:${Math.floor(j / 16)}`;
          if (!chunks.has(key)) chunks.set(key, { ranges: [], bounds: new THREE.Box3() });
          const chunk = chunks.get(key);
          chunk.ranges.push(start, vertices.length);
          for (let k = start; k < vertices.length; k += 3)
            chunk.bounds.expandByPoint(boundPoint.set(vertices[k], vertices[k + 1], vertices[k + 2]));
        }
      }
      if (!vertices.length) return;
      for (const chunk of chunks.values()) chunk.bounds.expandByScalar(1e-5);
      const buffer = new THREE.BufferGeometry();
      buffer.setAttribute('position', new THREE.Float32BufferAttribute(vertices, 3));
      terrainChunks = { positions: buffer.attributes.position.array, chunks: [...chunks.values()] };
      buffer.computeVertexNormals();
      const mesh = new THREE.Mesh(buffer, new THREE.MeshLambertMaterial({ color: 0x30463e, side: THREE.DoubleSide }));
      mesh.renderOrder = -3;
      content.add(mesh);
    }
    function visibleTerrainBounds() {
      if (!terrainChunks) return null;
      const matrix = new THREE.Matrix4().multiplyMatrices(camera.projectionMatrix, camera.matrixWorldInverse),
        frustum = new THREE.Frustum().setFromProjectionMatrix(matrix),
        result = { xmin: Infinity, xmax: -Infinity, zmin: Infinity, zmax: -Infinity };
      const include = (x, z) => {
        result.xmin = Math.min(result.xmin, x); result.xmax = Math.max(result.xmax, x);
        result.zmin = Math.min(result.zmin, z); result.zmax = Math.max(result.zmax, z);
      };
      for (const chunk of terrainChunks.chunks) {
        const box = chunk.bounds;
        if (!frustum.intersectsBox(box)) continue;
        const inside = frustum.planes.every((plane) => {
          const n = plane.normal;
          return n.x * (n.x >= 0 ? box.min.x : box.max.x) +
            n.y * (n.y >= 0 ? box.min.y : box.max.y) +
            n.z * (n.z >= 0 ? box.min.z : box.max.z) + plane.constant >= 0;
        });
        if (inside) {
          include(box.min.x, box.min.z); include(box.max.x, box.max.z);
          continue;
        }
        const positions = terrainChunks.positions;
        for (let r = 0; r < chunk.ranges.length; r += 2)
          for (let k = chunk.ranges[r]; k < chunk.ranges[r + 1]; k += 9) {
            let polygon = [0, 3, 6].map((offset) => new THREE.Vector3(
              positions[k + offset], positions[k + offset + 1], positions[k + offset + 2]));
            for (const plane of frustum.planes) {
              const clipped = [];
              for (let i = 0; i < polygon.length; i++) {
                const a = polygon[i], b = polygon[(i + 1) % polygon.length],
                  da = plane.distanceToPoint(a), db = plane.distanceToPoint(b);
                if (da >= 0) clipped.push(a);
                if ((da >= 0) !== (db >= 0)) clipped.push(a.clone().lerp(b, da / (da - db)));
              }
              polygon = clipped;
              if (!polygon.length) break;
            }
            for (const point of polygon) include(point.x, point.z);
          }
      }
      return result;
    }
    function addImagery(source, group, online = false, batch = null) {
      const generation = revision, requests = [];
      for (const tile of source) {
        const n = 2 ** tile.z, vertices = [], uv = [],
          latitudeAt = (v) => Math.atan(Math.sinh(Math.PI * (1 - 2 * (tile.y + v) / n))) * 180 / Math.PI,
          north = latitudeAt(0), south = latitudeAt(1), west = tile.x / n * 360 - 180,
          east = (tile.x + 1) / n * 360 - 180;
        if (terrain && ((terrain.latitudes_deg.length > 1 &&
          (north < terrain.latitudes_deg[0] || south > terrain.latitudes_deg.at(-1))) ||
          (terrain.longitudes_deg.length > 1 &&
          (east < terrain.longitudes_deg[0] || west > terrain.longitudes_deg.at(-1))))) continue;
        const latStep = terrain?.latitudes_deg.length > 1 ? terrain.latitudes_deg[1] - terrain.latitudes_deg[0] : Infinity,
          lonStep = terrain?.longitudes_deg.length > 1 ? terrain.longitudes_deg[1] - terrain.longitudes_deg[0] : Infinity,
          divisions = Math.min(32, Math.max(4, Math.ceil((north - south) / latStep), Math.ceil((east - west) / lonStep)));
        const vertex = (u, v) => {
          const longitude = ((tile.x + u) / n) * 360 - 180,
            latitude = latitudeAt(v),
            projected = StrewnTrajectory.projectSpace(model.profile, [0, 0, 0, 0, 0, latitude, longitude]);
          return { x: (projected.x - geometry.xmin) * geometry.scale,
            z: (projected.z - geometry.zmin) * geometry.scale, lat: latitude, lon: longitude, u, v: 1 - v };
        };
        for (let y = 0; y < divisions; y++) for (let x = 0; x < divisions; x++) {
          const a = vertex(x / divisions, y / divisions), b = vertex((x + 1) / divisions, y / divisions),
            c = vertex(x / divisions, (y + 1) / divisions), d = vertex((x + 1) / divisions, (y + 1) / divisions);
          for (let polygon of [[a, b, c], [b, d, c]]) {
            polygon = clippedSurface(polygon);
            for (let i = 1; i + 1 < polygon.length; i++) {
              const points = [polygon[0], polygon[i], polygon[i + 1]], heights = points.map(surfaceHeight);
              if (heights.some((height) => height === null)) continue;
              points.forEach((point, index) => {
                vertices.push(point.x, heights[index], point.z); uv.push(point.u, point.v);
              });
            }
          }
        }
        if (!vertices.length) continue;
        requests.push(new Promise((resolve) => {
          const image = new Image();
          let timeout = null, settled = false;
          const finish = (success) => {
            if (settled) return;
            settled = true;
            if (timeout !== null) clearTimeout(timeout);
            pendingImages.delete(cancel);
            batch?.cancellations.delete(cancel);
            image.onload = image.onerror = null;
            if (!success) image.removeAttribute('src');
            resolve(success);
          };
          const cancel = () => finish(false);
          pendingImages.add(cancel);
          batch?.cancellations.add(cancel);
          try {
            image.crossOrigin = 'anonymous';
            image.onload = () => {
              if (settled || revision !== generation || (batch && batch.serial !== imagerySerial)) {
                finish(false);
                return;
              }
              const texture = new THREE.Texture(image);
              texture.needsUpdate = true;
              texture.colorSpace = THREE.SRGBColorSpace;
              texture.anisotropy = renderer.capabilities.getMaxAnisotropy();
              const buffer = new THREE.BufferGeometry();
              buffer.setAttribute('position', new THREE.Float32BufferAttribute(vertices, 3));
              buffer.setAttribute('uv', new THREE.Float32BufferAttribute(uv, 2));
              const material = new THREE.MeshBasicMaterial({ map: texture, side: THREE.DoubleSide,
                depthTest: false, depthWrite: false });
              const mesh = new THREE.Mesh(buffer, material);
              mesh.renderOrder = online ? -0.5 : -2;
              if (online) mesh.userData.tileKey = `${tile.z}/${tile.x}/${tile.y}`;
              group.add(mesh);
              render(particles, currentTime);
              finish(true);
            };
            image.onerror = () => finish(false);
            if (online) timeout = setTimeout(() => finish(false), 15000);
            image.src = tile.url;
          } catch (_) {
            finish(false);
          }
        }));
      }
      return Promise.all(requests);
    }
    function onlineTiles() {
      const rad = Math.PI / 180, origin = model.profile,
        lat0 = origin.latitude * rad,
        direction = new THREE.Vector3(0, 0, -1).transformDirection(camera.matrixWorld),
        planes = [geometry.groundMin, geometry.groundMax],
        visible = [];
      let bounds = visibleTerrainBounds();
      if (!bounds) {
        for (const x of [-1, 1]) for (const y of [-1, 1]) {
          const ray = new THREE.Vector3(x, y, 0).unproject(camera);
          for (const plane of planes) {
            const distance = (plane - ray.y) / direction.y;
            const hit = ray.clone().addScaledVector(direction, distance);
            visible.push(hit);
          }
        }
        bounds = { xmin: Math.min(...visible.map((p) => p.x)), xmax: Math.max(...visible.map((p) => p.x)),
          zmin: Math.min(...visible.map((p) => p.z)), zmax: Math.max(...visible.map((p) => p.z)) };
      }
      const xmin = Math.max(0, bounds.xmin), xmax = Math.min(geometry.width, bounds.xmax),
        zmin = Math.max(0, bounds.zmin), zmax = Math.min(geometry.depth, bounds.zmax);
      if (xmin >= xmax || zmin >= zmax) return { level: 0, tiles: [], key: 'empty' };
      const corners = [];
      for (const x of [geometry.xmin + xmin / geometry.scale, geometry.xmin + xmax / geometry.scale])
        for (const z of [geometry.zmin + zmin / geometry.scale, geometry.zmin + zmax / geometry.scale]) {
          const position = StrewnTrajectory.unprojectSpace(origin, x, z), lat = position.latitude * rad,
            lon = (origin.longitude + ((((position.longitude - origin.longitude + 540) % 360) + 360) % 360) - 180) * rad;
          corners.push({ x: (lon / Math.PI + 1) / 2,
            y: (1 - Math.asinh(Math.tan(Math.max(-1.4844, Math.min(1.4844, lat)))) / Math.PI) / 2 });
        }
      const xs = corners.map((p) => p.x), ys = corners.map((p) => p.y),
        resolution = Math.max(1e-6, 2 * half / (geometry.scale * canvas.clientHeight * pixelRatio)),
        desired = Math.ceil(Math.log2(40075.0167 * Math.max(0.01, Math.cos(lat0)) / (256 * resolution)));
      let level = Math.max(0, Math.min(19, desired)), tileBounds;
      do {
        const n = 2 ** level;
        tileBounds = { x0: Math.floor(Math.min(...xs) * n), x1: Math.floor(Math.max(...xs) * n),
          y0: Math.max(0, Math.floor(Math.min(...ys) * n)), y1: Math.min(n - 1, Math.floor(Math.max(...ys) * n)) };
        if ((tileBounds.x1 - tileBounds.x0 + 1) * (tileBounds.y1 - tileBounds.y0 + 1) <= 64 || level === 0) break;
        level--;
      } while (true);
      const n = 2 ** level, result = [];
      for (let y = tileBounds.y0; y <= tileBounds.y1; y++) for (let x = tileBounds.x0; x <= tileBounds.x1; x++) {
        const wrappedX = ((x % n) + n) % n;
        result.push({ z: level, x: wrappedX, y,
          url: imageryUrl.replace('{z}', level).replace('{y}', y).replace('{x}', wrappedX) });
      }
      return { level, tiles: result, key: `${level}/${tileBounds.x0}/${tileBounds.x1}/${tileBounds.y0}/${tileBounds.y1}` };
    }
    function queueOnlineImagery() {
      if (!imageryUrl || imageryTimer !== null) return;
      imageryTimer = setTimeout(() => {
        imageryTimer = null;
        if (!model) return;
        const selection = onlineTiles();
        if (selection.key === imagerySelection) return;
        if (imagerySelection !== null) imageryRetryDelay = 1000;
        if (imageryRetryTimer !== null) clearTimeout(imageryRetryTimer);
        imageryRetryTimer = null;
        imagerySelection = selection.key;
        if (imageryBatch) {
          for (const cancel of [...imageryBatch.cancellations]) cancel();
          imageryBatch.group.traverse((item) => {
            item.geometry?.dispose(); item.material?.map?.dispose(); item.material?.dispose();
          });
          content.remove(imageryBatch.group);
        }
        const serial = ++imagerySerial, generation = revision, group = new THREE.Group();
        const batch = { serial, group, cancellations: new Set() };
        imageryBatch = batch;
        const existing = onlineGroup?.userData.level === selection.level
          ? new Set(onlineGroup.children.map((mesh) => mesh.userData.tileKey)) : new Set();
        const needed = selection.tiles.filter((tile) => !existing.has(`${tile.z}/${tile.x}/${tile.y}`));
        content.add(group);
        addImagery(needed, group, true, batch).then((loaded) => {
          if (generation !== revision) return;
          if (serial !== imagerySerial) {
            return;
          }
          imageryBatch = null;
          if (loaded.some(Boolean)) {
            if (onlineGroup?.userData.level === selection.level) {
              for (const mesh of [...group.children]) onlineGroup.add(mesh);
              content.remove(group);
            } else {
              if (onlineGroup) {
                onlineGroup.traverse((item) => { item.geometry?.dispose(); item.material?.map?.dispose(); item.material?.dispose(); });
                content.remove(onlineGroup);
              }
              onlineGroup = group;
              onlineGroup.userData.level = selection.level;
            }
            for (const mesh of onlineGroup.children) mesh.renderOrder = -1;
          } else {
            content.remove(group);
          }
          if (onlineGroup?.userData.level === selection.level) {
            const wanted = new Set(selection.tiles.map((tile) => `${tile.z}/${tile.x}/${tile.y}`));
            for (const mesh of [...onlineGroup.children]) {
              if (wanted.has(mesh.userData.tileKey)) continue;
              onlineGroup.remove(mesh);
              mesh.geometry.dispose();
              mesh.material.map.dispose();
              mesh.material.dispose();
            }
          }
          if (loaded.some((ok) => !ok)) {
            const delay = imageryRetryDelay;
            imageryRetryDelay = Math.min(imageryRetryDelay * 2, 30000);
            imageryRetryTimer = setTimeout(() => {
              imageryRetryTimer = null;
              if (model && imagerySelection === selection.key) {
                imagerySelection = null;
                queueOnlineImagery();
              }
            }, delay);
          } else {
            imageryRetryDelay = 1000;
          }
          render(particles, currentTime);
        });
      }, 200);
    }
    function setModel(value) {
      clear();
      model = value;
      zoom = 1; panX = 0; panY = 0;
      if (!model) return;
      let zmin = Infinity, zmax = -Infinity;
      for (const track of model.tracks)
        for (const row of track.rows) {
          const z = StrewnTrajectory.projectSpace(model.profile, row).z;
          zmin = Math.min(zmin, z);
          zmax = Math.max(zmax, z);
        }
      const zspan = Math.max(0.1, (zmax - zmin) * 1.08,
        (model.profile.xmax - model.profile.xmin) * 0.3,
        (model.profile.ymax - model.profile.ymin) * 0.08), center = (zmin + zmax) / 2;
      geometry = {
        xmin: model.profile.xmin,
        ymin: model.profile.ymin,
        zmin: center - zspan / 2,
        dx: model.profile.xmax - model.profile.xmin,
        dy: model.profile.ymax - model.profile.ymin,
        dz: zspan,
        groundMin: 0,
        groundMax: 0,
      };
      if (terrain) {
        let ymax = model.profile.ymax;
        geometry.groundMin = Infinity;
        geometry.groundMax = -Infinity;
        for (const height of terrain.heights_wgs84_m) {
          geometry.ymin = Math.min(geometry.ymin, height / 1000);
          ymax = Math.max(ymax, height / 1000);
          geometry.groundMin = Math.min(geometry.groundMin, height / 1000);
          geometry.groundMax = Math.max(geometry.groundMax, height / 1000);
        }
        if (!Number.isFinite(geometry.groundMin)) geometry.groundMin = geometry.groundMax = 0;
        geometry.dy = ymax - geometry.ymin;
      }
      geometry.scale = 100 / Math.max(geometry.dx, geometry.dy, geometry.dz);
      geometry.groundMin = (geometry.groundMin - geometry.ymin) * geometry.scale;
      geometry.groundMax = (geometry.groundMax - geometry.ymin) * geometry.scale;
      geometry.width = geometry.dx * geometry.scale;
      geometry.height = geometry.dy * geometry.scale;
      geometry.depth = geometry.dz * geometry.scale;
      const p = (x, y, z) => new THREE.Vector3(x, y, z),
        { width, height, depth, scale } = geometry,
        ground = -geometry.ymin * scale,
        xTicks = ticks(geometry.xmin, geometry.xmin + geometry.dx, width < 45 ? 2 : 5),
        yTicks = ticks(geometry.ymin, geometry.ymin + geometry.dy, 5),
        zTicks = ticks(geometry.zmin, geometry.zmin + geometry.dz, 3);
      for (const t of xTicks) {
        const x = (t.value - geometry.xmin) * scale;
        content.add(line([p(x, 0, 0), p(x, height, 0)], 0x283333));
        content.add(line([p(x, ground, 0), p(x, ground, depth)], 0x283333));
        content.add(label(t.text, p(x, -4, 0)));
      }
      for (const t of yTicks) {
        const y = (t.value - geometry.ymin) * scale;
        content.add(line([p(0, y, 0), p(width, y, 0)], 0x283333));
        content.add(label(t.text, p(-4, y, 0)));
      }
      for (const t of zTicks) {
        const z = (t.value - geometry.zmin) * scale;
        content.add(line([p(0, ground, z), p(width, ground, z)], 0x283333));
        if (t.value !== 0)
          content.add(label(t.text, p(-5, ground - 3, z)));
      }
      content.add(line([p(0, height, 0), p(0, 0, 0), p(width, 0, 0)], 0x647472));
      content.add(line([p(0, ground, 0), p(0, ground, depth)], 0x647472));
      content.add(label('WGS84 height / km', p(2, height + 6, 0)));
      content.add(label(model.profile.hasHeading ? 'Along-entry distance / km' : 'Northward distance / km',
        p(width / 2, -9, 0)));
      const crossLabel = label(model.profile.hasHeading ? 'Cross-entry (+ right) / km' : 'Eastward / km',
        p(-3, ground - 20, depth), true);
      crossLabel.userData.baseY = crossLabel.position.y;
      content.add(crossLabel);
      addTerrain();
      addImagery(tiles, content);
      for (const track of model.tracks) {
        const path = track.rows.map(point);
        content.add(track.generation === 0 ? primaryLine(path) : line(path, 0xe7f7fc, 0.32));
      }
      for (const marker of model.markers) {
        if (marker.kind === 'height') continue;
        const at = point(marker.row), r = 0.7;
        const shapes = marker.kind === 'breakup'
          ? [line([p(at.x - r, at.y - r, at.z), p(at.x + r, at.y + r, at.z)], 0x9bacb3),
             line([p(at.x - r, at.y + r, at.z), p(at.x + r, at.y - r, at.z)], 0x9bacb3)]
          : [line(Array.from({ length: 17 }, (_, i) => {
              const angle = i * Math.PI / 8;
              return p(at.x + r * Math.cos(angle), at.y + r * Math.sin(angle), at.z);
            }), 0x9bacb3)];
        content.add(...shapes);
        markers.push({ marker, shapes });
      }
      const buffer = new THREE.BufferGeometry();
      buffer.setAttribute('position', new THREE.Float32BufferAttribute(new Float32Array(model.tracks.length * 3), 3));
      buffer.setAttribute('color', new THREE.Float32BufferAttribute(new Float32Array(model.tracks.length * 3), 3));
      buffer.setAttribute('pointSize', new THREE.Float32BufferAttribute(new Float32Array(model.tracks.length), 1));
      buffer.setAttribute('landed', new THREE.Float32BufferAttribute(new Float32Array(model.tracks.length), 1));
      buffer.setDrawRange(0, 0);
      const material = new THREE.ShaderMaterial({
        transparent: true, depthWrite: false, vertexColors: true,
        vertexShader: `attribute float pointSize; attribute float landed; varying vec3 pointColor; varying float isLanded;
          void main() { pointColor = color; isLanded = landed; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
            gl_PointSize = pointSize; }`,
        fragmentShader: `varying vec3 pointColor; varying float isLanded;
          void main() { float d = length(gl_PointCoord - vec2(0.5)); if (d > 0.5) discard;
            vec3 border = isLanded > 0.5 ? vec3(0.13, 0.25, 0.28) : vec3(1.0);
            gl_FragColor = vec4(d > 0.38 ? border : pointColor, 1.0); }`,
      });
      points = new THREE.Points(buffer, material);
      points.frustumCulled = false;
      content.add(points);
    }
    function render(states, time) {
      if (!model || !points || !canvas.clientWidth || !canvas.clientHeight) return;
      particles = states;
      currentTime = time;
      const positions = points.geometry.attributes.position,
        colors = points.geometry.attributes.color,
        sizes = points.geometry.attributes.pointSize,
        landed = points.geometry.attributes.landed;
      states.forEach((state, i) => {
        const p = point(state.row),
          f = Math.max(0, Math.min(1, (Math.log10(Math.max(1e-30, state.row[2])) - model.lo) /
            Math.max(1e-9, model.hi - model.lo))),
          color = palette(f);
        positions.setXYZ(i, p.x, p.y, p.z);
        colors.setXYZ(i, color[0] / 255, color[1] / 255, color[2] / 255);
        sizes.setX(i, (6 + 6 * f) * pixelRatio);
        landed.setX(i, state.landed ? 1 : 0);
      });
      positions.needsUpdate = colors.needsUpdate = sizes.needsUpdate = landed.needsUpdate = true;
      points.geometry.setDrawRange(0, states.length);
      for (const { marker, shapes } of markers) {
        const color = marker.row[0] <= time ? (marker.kind === 'breakup' ? 0xe5ac59 : 0x56c5a8) : 0x9bacb3;
        for (const shape of shapes) shape.material.color.setHex(color);
      }
      const width = canvas.clientWidth, height = canvas.clientHeight, aspect = width / height;
      renderer.getSize(size);
      if (size.x !== width || size.y !== height) renderer.setSize(width, height, false);
      for (const sprite of labels)
        if (sprite.userData.baseY !== undefined)
          sprite.position.y = sprite.userData.baseY - (width < 520 ? 10 : 0);
      let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
      for (const x of [-5, geometry.width])
        for (const y of [width < 520 ? -32 : -22, geometry.height + 6])
          for (const z of [0, geometry.depth]) {
            const corner = new THREE.Vector3(x, y, z).applyMatrix4(baseView);
            xmin = Math.min(xmin, corner.x); xmax = Math.max(xmax, corner.x);
            ymin = Math.min(ymin, corner.y); ymax = Math.max(ymax, corner.y);
          }
      const availableWidth = Math.max(width * 0.7, width - 80),
        availableHeight = Math.max(height * 0.7, height - 45),
        fitScale = Math.min(availableWidth / (xmax - xmin), availableHeight / (ymax - ymin));
      half = height / (2 * fitScale) * zoom;
      camera.position.copy(basePosition)
        .addScaledVector(cameraRight, (xmin + xmax) / 2 + panX)
        .addScaledVector(cameraUp, (ymin + ymax) / 2 + panY);
      camera.updateMatrixWorld();
      camera.left = -half * aspect; camera.right = half * aspect;
      camera.top = half; camera.bottom = -half;
      const labelHeight = half * 2 * 20 / height;
      for (const sprite of labels)
        sprite.scale.set(labelHeight * sprite.userData.aspect, labelHeight, 1);
      camera.updateProjectionMatrix();
      renderer.render(scene, camera);
      queueOnlineImagery();
    }
    function select(event) {
      if (!model) return;
      const rect = canvas.getBoundingClientRect();
      let nearest = null, radius = 13;
      const candidates = [
        ...particles.map((state) => ({ row: state.row, track: state.track, landed: state.landed })),
        ...model.markers.filter((marker) => marker.kind !== 'height'),
      ];
      for (const candidate of candidates) {
        const p = point(candidate.row).project(camera);
        if (p.z < -1 || p.z > 1) continue;
        const dx = (p.x + 1) * rect.width / 2 - (event.clientX - rect.left),
          dy = (1 - p.y) * rect.height / 2 - (event.clientY - rect.top),
          distance = Math.hypot(dx, dy);
        if (distance < radius) { nearest = candidate; radius = distance; }
      }
      if (nearest) onSelect(nearest);
    }
    canvas.addEventListener('wheel', (event) => {
      if (!model) return;
      event.preventDefault();
      const rect = canvas.getBoundingClientRect(), oldHalf = half, previousZoom = zoom,
        delta = event.deltaY * (event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? rect.height : 1);
      zoom = Math.max(0.005, Math.min(20, zoom * Math.exp(delta * 0.001)));
      // Keep the position under the pointer fixed while zooming.
      const newHalf = oldHalf * zoom / previousZoom;
      panX += (event.clientX - rect.left - rect.width / 2) * (oldHalf - newHalf) * 2 / rect.height;
      panY += (rect.height / 2 - (event.clientY - rect.top)) * (oldHalf - newHalf) * 2 / rect.height;
      render(particles, currentTime);
    }, { passive: false });
    canvas.addEventListener('pointerdown', (event) => {
      if (!model || event.button !== 0) return;
      drag = { id: event.pointerId, x: event.clientX, y: event.clientY, panX, panY,
        scale: 2 * half / canvas.clientHeight, moved: false };
      canvas.setPointerCapture(event.pointerId);
      canvas.classList.add('dragging');
    });
    canvas.addEventListener('pointermove', (event) => {
      if (!drag || drag.id !== event.pointerId) return;
      const dx = event.clientX - drag.x, dy = event.clientY - drag.y;
      if (!drag.moved && Math.hypot(dx, dy) < 4) return;
      drag.moved = true;
      panX = drag.panX - dx * drag.scale;
      panY = drag.panY + dy * drag.scale;
      render(particles, currentTime);
    });
    function endDrag(event) {
      if (!drag || drag.id !== event.pointerId) return;
      const click = !drag.moved && event.type === 'pointerup';
      drag = null;
      canvas.classList.remove('dragging');
      if (canvas.hasPointerCapture(event.pointerId)) canvas.releasePointerCapture(event.pointerId);
      if (click) select(event);
    }
    canvas.addEventListener('pointerup', endDrag);
    canvas.addEventListener('pointercancel', endDrag);
    function resetView() {
      zoom = 1; panX = 0; panY = 0;
      render(particles, currentTime);
    }
    return { setModel, render, resetView };
  }
  root.StrewnSpaceView = { create };
})(globalThis);
