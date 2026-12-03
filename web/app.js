(function () {
  'use strict';

  var SVG_NS = 'http://www.w3.org/2000/svg';
  var REFRESH_MS = 5000;
  var COLORS = [
    '#2563eb', '#dc2626', '#059669', '#d97706',
    '#7c3aed', '#0891b2', '#db2777', '#4f46e5'
  ];

  var state = {
    files: [],
    selected: new Set(),
    cache: {},
    metric: 'ber'
  };

  var els = {
    list: document.getElementById('resultList'),
    chart: document.getElementById('chart'),
    legend: document.getElementById('legend'),
    tableBody: document.getElementById('tableBody'),
    status: document.getElementById('status'),
    refresh: document.getElementById('refreshBtn')
  };

  function setStatus(text, isError) {
    els.status.textContent = 'Status: ' + text;
    els.status.classList.toggle('error', !!isError);
  }

  function fetchJson(url) {
    return fetch(url, { cache: 'no-store' }).then(function (response) {
      if (!response.ok) {
        throw new Error('HTTP ' + response.status);
      }
      return response.json();
    });
  }

  function num(value) {
    var n = Number(value);
    return isFinite(n) ? n : 0;
  }

  function formatRate(value) {
    var n = num(value);
    if (n <= 0) {
      return '0';
    }
    if (n < 1e-4) {
      return n.toExponential(2);
    }
    return n.toFixed(6).replace(/0+$/, '').replace(/\.$/, '');
  }

  function formatSize(bytes) {
    var n = num(bytes);
    return n < 1024 ? n + ' B' : (n / 1024).toFixed(1) + ' KB';
  }

  function blerOf(point) {
    if (point.bler_sim !== undefined && point.bler_sim !== null) {
      return num(point.bler_sim);
    }
    if (point.bler !== undefined && point.bler !== null) {
      return num(point.bler);
    }
    if (point.fer !== undefined && point.fer !== null) {
      return num(point.fer);
    }
    var bits = num(point.bits);
    return bits > 0 ? num(point.errors) / bits : 0;
  }

  function valueOf(point) {
    if (state.metric === 'bler') {
      return blerOf(point);
    }
    return num(point.ber_sim !== undefined ? point.ber_sim : point.ber);
  }

  function loadList() {
    return fetchJson('/api/results').then(function (items) {
      state.files = Array.isArray(items) ? items : [];
      var present = new Set(state.files.map(function (file) { return file.name; }));
      state.selected.forEach(function (name) {
        if (!present.has(name)) {
          state.selected.delete(name);
          delete state.cache[name];
        }
      });
      renderList();
      setStatus('updated ' + new Date().toLocaleTimeString(), false);
      state.cache = {};
      return refreshSelected();
    }).catch(function (error) {
      setStatus('refresh failed: ' + error.message, true);
    });
  }

  function renderList() {
    els.list.textContent = '';
    if (state.files.length === 0) {
      var empty = document.createElement('p');
      empty.className = 'empty';
      empty.textContent = 'No results found.';
      els.list.appendChild(empty);
      return;
    }

    state.files.forEach(function (file) {
      var row = document.createElement('label');
      row.className = 'result-item';

      var checkbox = document.createElement('input');
      checkbox.type = 'checkbox';
      checkbox.checked = state.selected.has(file.name);
      checkbox.addEventListener('change', function () {
        if (checkbox.checked) {
          state.selected.add(file.name);
        } else {
          state.selected.delete(file.name);
        }
        refreshSelected();
      });

      var info = document.createElement('span');
      info.className = 'result-info';
      var name = document.createElement('span');
      name.className = 'result-name';
      name.textContent = file.name;
      var meta = document.createElement('span');
      meta.className = 'result-meta';
      meta.textContent = formatSize(file.size) + '  |  ' + (file.mtime || '');
      info.appendChild(name);
      info.appendChild(meta);

      row.appendChild(checkbox);
      row.appendChild(info);
      els.list.appendChild(row);
    });
  }

  function refreshSelected() {
    var names = Array.from(state.selected);
    var jobs = names.map(function (name) {
      if (state.cache[name]) {
        return Promise.resolve(state.cache[name]);
      }
      return fetchJson('/api/result?name=' + encodeURIComponent(name))
        .then(function (data) {
          state.cache[name] = data;
          return data;
        })
        .catch(function () {
          return null;
        });
    });

    return Promise.all(jobs).then(function (dataList) {
      var pairs = [];
      dataList.forEach(function (data, index) {
        if (data && Array.isArray(data.points)) {
          pairs.push({ name: names[index], data: data });
        }
      });
      drawChart(pairs);
      drawTable(pairs);
    });
  }

  function svgNode(name, attrs, text) {
    var node = document.createElementNS(SVG_NS, name);
    Object.keys(attrs || {}).forEach(function (key) {
      node.setAttribute(key, String(attrs[key]));
    });
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function drawChart(pairs) {
    els.chart.textContent = '';
    els.legend.textContent = '';

    var width = Math.max(640, els.chart.clientWidth - 8);
    var height = 420;
    var margin = { left: 68, right: 20, top: 18, bottom: 48 };
    var plotW = width - margin.left - margin.right;
    var plotH = height - margin.top - margin.bottom;
    var svg = svgNode('svg', {
      viewBox: '0 0 ' + width + ' ' + height,
      width: '100%',
      height: height,
      role: 'img'
    });

    var snrs = [];
    pairs.forEach(function (pair) {
      pair.data.points.forEach(function (point) {
        snrs.push(num(point.snr_db));
      });
    });
    var xMin = snrs.length ? Math.min.apply(null, snrs) : 0;
    var xMax = snrs.length ? Math.max.apply(null, snrs) : 20;
    if (xMax - xMin < 1e-9) {
      xMin -= 1;
      xMax += 1;
    }

    function xScale(value) {
      return margin.left + ((num(value) - xMin) / (xMax - xMin)) * plotW;
    }
    function yScale(value) {
      var v = num(value);
      if (v <= 0) {
        v = 1e-6;
      }
      v = Math.max(1e-6, Math.min(1, v));
      var fraction = (Math.log(v) / Math.LN10 + 6) / 6;
      return margin.top + (1 - fraction) * plotH;
    }

    svg.appendChild(svgNode('rect', {
      x: margin.left, y: margin.top, width: plotW, height: plotH,
      fill: '#ffffff', stroke: '#cbd5e1'
    }));

    for (var decade = 0; decade <= 6; decade++) {
      var yValue = Math.pow(10, -decade);
      var y = yScale(yValue);
      svg.appendChild(svgNode('line', {
        x1: margin.left, y1: y, x2: margin.left + plotW, y2: y,
        stroke: decade === 0 ? '#94a3b8' : '#e2e8f0',
        'stroke-width': 1
      }));
      svg.appendChild(svgNode('text', {
        x: margin.left - 8, y: y + 4, 'text-anchor': 'end',
        'font-size': 11, fill: '#475569'
      }, decade === 0 ? '1' : '1e-' + decade));
    }

    var ticks = 5;
    for (var i = 0; i <= ticks; i++) {
      var tickValue = xMin + (xMax - xMin) * i / ticks;
      var x = xScale(tickValue);
      svg.appendChild(svgNode('line', {
        x1: x, y1: margin.top + plotH, x2: x, y2: margin.top + plotH + 5,
        stroke: '#94a3b8', 'stroke-width': 1
      }));
      svg.appendChild(svgNode('text', {
        x: x, y: margin.top + plotH + 20, 'text-anchor': 'middle',
        'font-size': 11, fill: '#475569'
      }, tickValue.toFixed(1)));
    }

    svg.appendChild(svgNode('text', {
      x: margin.left + plotW / 2, y: height - 8, 'text-anchor': 'middle',
      'font-size': 12, fill: '#334155'
    }, 'SNR (dB)'));
    svg.appendChild(svgNode('text', {
      x: 16, y: margin.top + plotH / 2, 'text-anchor': 'middle',
      'font-size': 12, fill: '#334155',
      transform: 'rotate(-90 16 ' + (margin.top + plotH / 2) + ')'
    }, state.metric.toUpperCase() + ' (log scale)'));

    pairs.forEach(function (pair, index) {
      var color = COLORS[index % COLORS.length];
      var points = pair.data.points.slice().sort(function (a, b) {
        return num(a.snr_db) - num(b.snr_db);
      });
      var path = points.map(function (point, pointIndex) {
        return (pointIndex === 0 ? 'M ' : 'L ') +
          xScale(point.snr_db).toFixed(2) + ' ' + yScale(valueOf(point)).toFixed(2);
      }).join(' ');
      if (path) {
        svg.appendChild(svgNode('path', {
          d: path, fill: 'none', stroke: color, 'stroke-width': 2,
          'stroke-linejoin': 'round'
        }));
      }
      points.forEach(function (point) {
        var cx = xScale(point.snr_db);
        var cy = yScale(valueOf(point));
        var circle = svgNode('circle', {
          cx: cx.toFixed(2), cy: cy.toFixed(2), r: 3.5,
          fill: '#ffffff', stroke: color, 'stroke-width': 2
        });
        circle.appendChild(svgNode('title', {},
          pair.name + ' | SNR=' + num(point.snr_db).toFixed(2) +
          ' dB | ' + state.metric.toUpperCase() + '=' +
          formatRate(valueOf(point))));
        svg.appendChild(circle);
      });

      var swatch = document.createElement('span');
      swatch.className = 'legend-swatch';
      swatch.style.backgroundColor = color;
      var label = document.createElement('span');
      label.textContent = pair.name;
      var legendItem = document.createElement('span');
      legendItem.className = 'legend-item';
      legendItem.appendChild(swatch);
      legendItem.appendChild(label);
      els.legend.appendChild(legendItem);
    });

    if (pairs.length === 0) {
      svg.appendChild(svgNode('text', {
        x: margin.left + plotW / 2, y: margin.top + plotH / 2,
        'text-anchor': 'middle', 'font-size': 14, fill: '#64748b'
      }, 'Select a result to plot.'));
    }
    els.chart.appendChild(svg);
  }

  function drawTable(pairs) {
    els.tableBody.textContent = '';
    var rows = [];
    pairs.forEach(function (pair) {
      pair.data.points.forEach(function (point) {
        rows.push({ name: pair.name, point: point });
      });
    });
    rows.sort(function (a, b) {
      var byName = a.name.localeCompare(b.name);
      return byName !== 0 ? byName : num(a.point.snr_db) - num(b.point.snr_db);
    });

    if (rows.length === 0) {
      var emptyRow = document.createElement('tr');
      var cell = document.createElement('td');
      cell.colSpan = 6;
      cell.className = 'empty';
      cell.textContent = 'Select a result to show data.';
      emptyRow.appendChild(cell);
      els.tableBody.appendChild(emptyRow);
      return;
    }

    var fragment = document.createDocumentFragment();
    rows.forEach(function (row) {
      var point = row.point;
      var tr = document.createElement('tr');
      [
        row.name,
        num(point.snr_db).toFixed(2),
        formatRate(point.ber_sim !== undefined ? point.ber_sim : point.ber),
        formatRate(blerOf(point)),
        String(num(point.errors)),
        String(num(point.bits))
      ].forEach(function (text) {
        var td = document.createElement('td');
        td.textContent = text;
        tr.appendChild(td);
      });
      fragment.appendChild(tr);
    });
    els.tableBody.appendChild(fragment);
  }

  els.refresh.addEventListener('click', function () {
    loadList();
  });

  Array.prototype.forEach.call(
    document.querySelectorAll('input[name="metric"]'),
    function (input) {
      input.addEventListener('change', function () {
        if (input.checked) {
          state.metric = input.value;
          refreshSelected();
        }
      });
    }
  );

  window.addEventListener('resize', function () {
    refreshSelected();
  });

  setInterval(loadList, REFRESH_MS);
  loadList();
})();
