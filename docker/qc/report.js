/* Settings above the plots of the technical QC report (qcReport.py inlines this file into the report).
   The settings (Reads / Percentage, Linear / Log scale, % of natural reads / % within class)
   are shown the same way everywhere, on a line of their own above the plot's other buttons, and look different
   from them. MultiQC's own toggles (percentage, log scale) are hidden and driven by these buttons; plots with a
   mode setting (a div.rm-modes in their description) have their datasets as mode x choice, and MultiQC's dataset
   buttons are replaced by one row of choices. Tables in a div.rm-after-plot are moved below their plot.
   Release 0.4.1: the plots of the section Groups (div.rm-modes.rm-by-column) have one mode per groupable column;
   the mode is chosen by "Colour samples by", not by a setting of their own.
   Release 0.4.1: the report's two views (Groups, Per sample), opened by buttons below General
   Statistics; a small table as the hover of the Groups plots; a band from Q1 to Q3 in the Groups read-length plot. */
(function () {
  var columnPlots = [];                         // the Groups plots: {modes, set(mode index)}

  // ---- Views. Read while the page is still being parsed (this script is in the guide, above the sections), so that
  // the views' sections are hidden before MultiQC draws the visible plots; MultiQC then leaves them undrawn, and they
  // are drawn when their view is opened.
  var views = {};                               // name -> [element ids]
  var viewsAfter = '';
  var viewsConfig = document.getElementById('rm-views-config');
  var canDraw = typeof window.renderPlot === 'function' && typeof window.Plotly === 'object';
  if (viewsConfig) {
    views = JSON.parse(viewsConfig.dataset.views);
    viewsAfter = viewsConfig.dataset.after;
    var css = '';
    Object.keys(views).forEach(function (name) {
      css += 'body:not(.rm-open-' + name + ') #rm-view-' + name + ' { display: none; }\n';
      views[name].forEach(function (id) { css += 'body:not(.rm-open-' + name + ') #' + id + ' { display: none; }\n'; });
    });
    var style = document.createElement('style');
    style.textContent = css;
    document.head.appendChild(style);
    if (!canDraw) {                             // not MultiQC 1.35's scripts: every view open, no buttons
      Object.keys(views).forEach(function (name) { document.body.classList.add('rm-open-' + name); });
    }
  }

  function drawPlots(name) {                    // as MultiQC does at load for the visible plots
    var container = document.getElementById('rm-view-' + name);
    if (!container || !window.mqc_plots) { return; }   // not yet: MultiQC then draws them itself, as they are visible
    container.querySelectorAll('.hc-plot').forEach(function (div) {
      var plot = window.mqc_plots[div.id];
      if (!plot) { return; }
      if (div.classList.contains('not_loaded')) {
        if (plot.deferRender) {                 // many samples: MultiQC's "Show plot" button
          div.classList.remove('not_loaded');
          div.innerHTML = '<button class="btn btn-outline-secondary btn-lg render_plot">Show plot</button>';
        } else {
          window.renderPlot(div.id);
        }
      } else if (plot.rendered) {
        window.Plotly.Plots.resize(div);        // drawn while hidden (or the window changed): fit its width
      }
    });
  }

  function openView(name, open) {               // one view at a time: opening one closes the other
    if (open) {
      Object.keys(views).forEach(function (other) { if (other !== name) { openView(other, false); } });
    }
    document.body.classList.toggle('rm-open-' + name, open);
    document.querySelectorAll('.rm-view-button[data-view="' + name + '"]').forEach(function (b) {
      b.classList.toggle('active', open);
      b.setAttribute('aria-expanded', open ? 'true' : 'false');
    });
    if (open) { drawPlots(name); }
  }

  var GROUPS_TEXT = 'mqc-section-wrapper-ribomarker_groups';   // the section Groups (its text, reasons, fold-out)
  var VIEW_TEXT = {groups: ['Groups', 'summaries per group of samples, for the column of Colour samples by'],
                   samples: ['Per sample', 'every sample in every plot, and the cutadapt and fastp sections']};

  function makeViews() {
    var after = document.getElementById(viewsAfter);
    if (!viewsConfig || !canDraw || !after) { return; }
    var bar = document.createElement('div');
    bar.id = 'rm-view-bar';
    var anchor = bar;
    after.parentNode.insertBefore(bar, after.nextSibling);
    Object.keys(views).forEach(function (name) {
      var b = document.createElement('button');
      b.type = 'button';
      b.className = 'btn rm-view-button';
      b.dataset.view = name;
      b.setAttribute('aria-expanded', 'false');
      b.innerHTML = '<span class="rm-view-arrow"></span><b></b><small></small>';
      b.querySelector('b').textContent = VIEW_TEXT[name][0];
      b.querySelector('small').textContent = VIEW_TEXT[name][1];
      b.addEventListener('click', function () { openView(name, !document.body.classList.contains('rm-open-' + name)); });
      bar.appendChild(b);
      var container = document.createElement('div');   // the view's sections, in order, below the buttons
      container.id = 'rm-view-' + name;
      container.className = 'rm-view';
      var head = document.createElement('div');
      head.className = 'rm-view-head';
      head.textContent = VIEW_TEXT[name][0];
      container.appendChild(head);
      views[name].forEach(function (id) {
        var el = document.getElementById(id);
        if (el) { container.appendChild(el); }
      });
      anchor.parentNode.insertBefore(container, anchor.nextSibling);
      anchor = container;
    });
    // A click on a link to a section of a closed view (the menu on the left) opens the view first, before the
    // browser or MultiQC scrolls to the section
    document.addEventListener('click', function (e) {
      var link = e.target.closest && e.target.closest('a[href^="#"]');
      if (!link) { return; }
      var target = document.getElementById(decodeURIComponent(link.getAttribute('href').slice(1)));
      var view = target && target.closest('.rm-view');
      if (view) { openView(view.id.replace('rm-view-', ''), true); }
    }, true);
  }
  document.addEventListener('DOMContentLoaded', makeViews);
  function settingsLine(container) {
    var line = container.querySelector(':scope > .rm-settings-line');
    if (!line) {
      line = document.createElement('div');
      line.className = 'rm-settings-line';
      container.insertBefore(line, container.firstChild);
    }
    return line;
  }

  function buttonRow(cls, options, active, onPick) {
    var group = document.createElement('div');
    group.className = 'btn-group ' + cls;
    var buttons = options.map(function (text, i) {
      var b = document.createElement('button');
      b.type = 'button';
      b.textContent = text;
      b.className = cls === 'rm-setting-group' ? 'btn btn-sm rm-setting' : 'btn btn-outline-secondary btn-sm';
      b.addEventListener('click', function (e) {
        e.preventDefault();
        onPick(i);
        buttons.forEach(function (x, j) { x.classList.toggle('active', j === i); });
      });
      group.appendChild(b);
      return b;
    });
    buttons[active].classList.add('active');
    return group;
  }

  function setting(container, label, options, active, onPick) {
    var wrap = document.createElement('span');
    wrap.className = 'rm-setting-wrap';
    var name = document.createElement('span');
    name.className = 'rm-setting-label';
    name.textContent = label + ':';
    wrap.appendChild(name);
    wrap.appendChild(buttonRow('rm-setting-group', options, active, onPick));
    settingsLine(container).appendChild(wrap);
  }

  document.addEventListener('DOMContentLoaded', function () {
    // MultiQC's toggles: percentage and log scale (RiboMarker plots and the tool sections alike)
    document.querySelectorAll('button.interactive-switch-group.percent-switch, button.interactive-switch-group.log10-switch')
      .forEach(function (toggle) {
        var percent = toggle.classList.contains('percent-switch');
        var ours = String(toggle.dataset.plotAnchor || '').indexOf('ribomarker_') === 0;
        var options = percent ? [ours ? 'Reads' : 'Counts', 'Percentage'] : ['Linear', 'Log'];
        toggle.style.display = 'none';
        setting(toggle.closest('.col-12') || toggle.parentNode, percent ? 'Values' : 'Scale', options,
                toggle.classList.contains('active') ? 1 : 0, function (i) {
                  if ((i === 1) !== toggle.classList.contains('active')) { toggle.click(); }
                });
      });
    // Tables collapsed below a plot: MultiQC puts a section's description above its plot, so they are moved
    // below it (div.rm-after-plot)
    document.querySelectorAll('div.rm-after-plot').forEach(function (div) {
      var section = div.closest('.mqc-section');
      if (section) { section.appendChild(div); }
    });
    // A mode setting over MultiQC datasets (mode x choice)
    document.querySelectorAll('div.rm-modes').forEach(function (cfg) {
      var anchor = cfg.dataset.anchor;
      var modes = JSON.parse(cfg.dataset.modes);
      var native = Array.prototype.slice.call(document.querySelectorAll(
        '.dataset-switch-group button[data-plot-anchor="' + anchor + '"]'));
      if (!native.length) { return; }
      if (native.length % modes.length) { return; }   // not mode x choice: leave MultiQC's buttons as they are
      var n = native.length / modes.length;
      var group = native[0].parentNode;
      var container = group.closest('.col-12') || group.parentNode;
      var state = {mode: 0, choice: 0};
      native.forEach(function (b, i) { if (b.classList.contains('active')) { state = {mode: Math.floor(i / n), choice: i % n}; } });
      function show() {
        var target = native[state.mode * n + state.choice];
        if (!target.classList.contains('active')) { target.click(); }
      }
      var choices = native.slice(0, n).map(function (b) { return b.textContent; });
      group.style.display = 'none';
      if (n > 1) {
        container.insertBefore(buttonRow('rm-choice-group', choices, state.choice, function (i) { state.choice = i; show(); }),
                               group);
      }
      if (cfg.classList.contains('rm-by-column')) {   // Groups: the column comes from "Colour samples by"
        columnPlots.push({modes: modes, set: function (i) { state.mode = i; show(); }});
        return;
      }
      setting(container, cfg.dataset.label || 'Values', modes, state.mode, function (i) { state.mode = i; show(); });
    });
  });

  // Colour samples by a sample-sheet column: the chosen column's values become MultiQC
  // highlight patterns, which colour the samples in every plot and table; plots whose series are the samples
  // (series_plots) get the colours directly. Waits until MultiQC has made its plots and toolbox.
  function escapeRegex(text) { return text.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'); }

  // the series of one group in the Groups plots: "<column>: <value>", lines with " median", " Q1", " Q3"
  function groupFilter(column, value, colour) {
    return window.make_colorsamples_filter('^' + escapeRegex(column + ': ' + value) + '( median| Q1| Q3)?$', colour);
  }

  // MultiQC's bar plots take a category colour as "r,g,b" (bar.js wraps it in rgb()); a hex colour there is invalid
  function rgbList(hex) {
    var n = parseInt(hex.slice(1), 16);
    return [(n >> 16) & 255, (n >> 8) & 255, n & 255].join(',');
  }

  var chosen = {};                              // column -> {value: colour picked in the key}; kept while the page is open

  function colourSamples(info, column, key) {
    var colourOf = {};                          // sample -> colour; {} = no colours
    var groups = [];
    key.textContent = '';
    if (column) {
      var values = info.columns[column];
      groups = values.filter(function (v, i) { return values.indexOf(v) === i; });
      if (groups.length > info.palette.length) {
        key.textContent = groups.length + ' different values: too many to colour (at most ' + info.palette.length + ').';
        groups = [];
      } else {
        chosen[column] = chosen[column] || {};
        var colourOfGroup = {};
        groups.forEach(function (g, i) { colourOfGroup[g] = chosen[column][g] || info.palette[i]; });
        info.samples.forEach(function (s, i) { colourOf[s] = colourOfGroup[values[i]]; });
        groups.forEach(function (g) {           // the key: one colour picker per value
          var item = document.createElement('label');
          item.className = 'rm-colour-chip';
          item.style.color = colourOfGroup[g];
          item.title = 'Click the square to choose the colour of ' + g;
          var picker = document.createElement('input');
          picker.type = 'color';
          picker.value = colourOfGroup[g];
          picker.addEventListener('change', function () {
            chosen[column][g] = picker.value;
            colourSamples(info, column, key);
          });
          item.appendChild(picker);
          item.appendChild(document.createTextNode(' ' + g));
          key.appendChild(item);
        });
      }
    }
    var filters = $('#mqc_col_filters').empty();
    groups.forEach(function (g) {
      var names = info.samples.filter(function (s, i) { return info.columns[column][i] === g; }).map(escapeRegex);
      var colour = colourOf[info.samples[info.columns[column].indexOf(g)]];
      filters.append(window.make_colorsamples_filter('^(' + names.join('|') + ')$', colour));
      // the group's series in the Groups plots: "<column>: <value>", lines with " median", " Q1", " Q3"
      filters.append(groupFilter(column, g, colour));
    });
    var shown = showGroups(column);
    if (shown && shown !== column) {            // (none), or a column that cannot group: the samples stay uncoloured,
      var shownValues = info.columns[shown];    // but the Groups plots keep their groups' colours (palette order)
      shownValues.filter(function (v, i) { return shownValues.indexOf(v) === i; }).forEach(function (g, i) {
        filters.append(groupFilter(shown, g, (chosen[shown] || {})[g] || info.palette[i % info.palette.length]));
      });
    }
    $('#mqc_cols .mqc_regex_mode input').prop('checked', true);
    info.series_plots.forEach(function (anchor) {
      var plot = window.mqc_plots[anchor];
      if (!plot) { return; }
      plot.datasets.forEach(function (dataset) {
        (dataset.cats || []).forEach(function (cat) {
          if (cat.rmOriginal === undefined) { cat.rmOriginal = cat.color; }
          cat.color = colourOf[cat.name] ? rgbList(colourOf[cat.name]) : cat.rmOriginal;
        });
      });
    });
    window.apply_mqc_highlights();               // re-renders every plot and table
  }

  // The section Groups: the chosen column's line and datasets; with (none) or a column that cannot group, the
  // first column that can, and a line that says so. The plots are never hidden (MultiQC draws only visible plots).
  function showGroups(column) {
    var box = document.querySelector('div.rm-groups');
    if (!box) { return; }
    var cfg = decode(box.dataset.config);
    if (!cfg.columns.length) { return ''; }
    // a chosen column that cannot group: the reason, and no group plots (no fallback to another
    // column); (none): the first column that can group
    var cannot = !!column && cfg.columns.indexOf(column) < 0;
    var shown = cannot ? '' : (column || cfg.first);
    box.textContent = cannot
      ? column + ' cannot group the samples (' + (cfg.reasons[column] || 'more than 8 values') + '); select a different grouping.'
      : column ? '' : 'Grouped by ' + shown + '; choose a column in \u201cColour samples by\u201d to colour the samples and group by it.';
    document.querySelectorAll('div.rm-group-info').forEach(function (div) {
      div.style.display = div.dataset.column === shown ? '' : 'none';
    });
    (views.groups || []).forEach(function (id) {   // the group plots' sections: all of the view but the section Groups
      var el = document.getElementById(id);
      if (el && id !== GROUPS_TEXT) { el.style.display = cannot ? 'none' : ''; }
    });
    if (cannot) { return ''; }
    columnPlots.forEach(function (plot) { plot.set(plot.modes.indexOf(shown)); });
    if (document.body.classList.contains('rm-open-groups')) { drawPlots('groups'); }   // shown again: fit their width
    return shown;
  }

  function decode(base64) {                     // base64 of UTF-8 JSON (qcReport.py)
    var bytes = Uint8Array.from(atob(base64), function (c) { return c.charCodeAt(0); });
    return JSON.parse(new TextDecoder('utf-8').decode(bytes));
  }

  // ---- The Groups plots' hover: a small table instead of Plotly's labels, with the numbers qcReport.py computed
  // (div.rm-hover: kind box, {units, numbers: per dataset {box: [n, median, q1, q3, min, max]}}; kind lines,
  // {numbers: per dataset {group: {n, x: [lengths], q: [[median, q1, q3] per length]}}}). MultiQC 1.35 draws a plot
  // with plot.buildTraces(); it is wrapped to turn Plotly's labels off (Plotly still sends the hover events) and, in
  // the read-length plot, to fill the band from Q1 to Q3. Without buildTraces, Plotly's own hover stays.
  var tip = null;

  function showTip(event, html) {
    if (!tip) {
      tip = document.createElement('div');
      tip.id = 'rm-tip';
      document.body.appendChild(tip);
    }
    tip.innerHTML = html;
    tip.style.display = 'block';
    var x = event.clientX + 16, y = event.clientY + 12;
    var w = tip.offsetWidth, h = tip.offsetHeight;
    if (x + w > window.innerWidth - 8) { x = event.clientX - w - 16; }
    if (y + h > window.innerHeight - 8) { y = Math.max(8, window.innerHeight - h - 8); }
    tip.style.left = x + 'px';
    tip.style.top = y + 'px';
  }

  function hideTip() { if (tip) { tip.style.display = 'none'; } }

  function escapeHtml(text) {
    return String(text).replace(/[&<>"]/g, function (c) { return {'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c]; });
  }

  function format(value, unit) {
    if (unit === '%') { return value.toFixed(value < 10 ? 2 : 1) + ' %'; }
    if (unit === 'reads' || unit === 'features') { return Math.round(value).toLocaleString('en-US'); }
    return value.toFixed(2) + (unit === 'nt' ? ' nt' : '');
  }

  function square(colour) { return '<span style="color:' + escapeHtml(colour || '#888') + '">&#9632;</span> '; }

  function rgba(colour, alpha) {               // '#rrggbb' or 'rgb(r, g, b)' (MultiQC's form) with an opacity
    var hex = /^#([0-9a-f]{6})$/i.exec(colour || '');
    var rgb = /^rgba?\((\d+),\s*(\d+),\s*(\d+)/i.exec(colour || '');
    var parts = hex ? rgbList('#' + hex[1]) : rgb ? [rgb[1], rgb[2], rgb[3]].join(',') : '128,128,128';
    return 'rgba(' + parts + ',' + alpha + ')';
  }

  function band(traces) {                       // series "<group> median", "<group> Q1", "<group> Q3", in this order
    traces.forEach(function (trace, i) {
      var match = / (median|Q1|Q3)$/.exec(trace.name || '');
      if (!match) { return; }
      var group = trace.name.slice(0, -match[0].length);
      trace.legendgroup = group;
      if (match[1] === 'median') { trace.name = group; return; }
      var q1 = match[1] === 'Q3' ? traces[i - 1] : traces[i + 1];
      var paired = q1 && (q1.name === group + (match[1] === 'Q3' ? ' Q1' : ' Q3') || q1.legendgroup === group);
      if (!paired) { return; }                  // not in the expected order: keep the dashed line
      trace.showlegend = false;
      trace.line = Object.assign({}, trace.line, {width: 0, dash: 'solid'});
      if (match[1] === 'Q3') {
        trace.fill = 'tonexty';
        trace.fillcolor = rgba(trace.line.color, 0.2);
      }
    });
  }

  function boxTable(numbers, unit, name, colour) {
    if (!numbers) { return ''; }
    var rows = [['n', numbers[0]], ['median', format(numbers[1], unit)],
                ['IQR (Q1\u2013Q3)', format(numbers[2], unit) + ' \u2013 ' + format(numbers[3], unit)],
                ['range (min\u2013max)', format(numbers[4], unit) + ' \u2013 ' + format(numbers[5], unit)]];
    return '<div class="rm-tip-head">' + square(colour) + escapeHtml(name) + '</div><table>'
      + rows.map(function (r) { return '<tr><td>' + r[0] + '</td><td>' + r[1] + '</td></tr>'; }).join('') + '</table>';
  }

  function lengthTable(numbers, x, colourOf) {
    var rows = Object.keys(numbers).map(function (group) {
      var at = numbers[group].x.indexOf(x);
      if (at < 0) { return ''; }
      var q = numbers[group].q[at];
      return '<tr><td>' + square(colourOf(group)) + escapeHtml(group) + ' (n = ' + numbers[group].n + ')</td><td>'
        + format(q[0], '%') + '</td><td>' + format(q[1], '%') + ' \u2013 ' + format(q[2], '%') + '</td></tr>';
    }).join('');
    return '<div class="rm-tip-head">' + escapeHtml(x) + ' nt</div><table><tr><th></th><th>median</th>'
      + '<th>IQR (Q1\u2013Q3)</th></tr>' + rows + '</table>';
  }

  function listen(div, plot, kind, cfg) {
    if (div.rmListening || typeof div.on !== 'function') { return; }
    div.rmListening = true;
    div.on('plotly_hover', function (data) {
      var point = data.points && data.points[0];
      var numbers = cfg.numbers[plot.activeDatasetIdx];
      if (!point || !numbers) { return; }
      if (kind === 'box') {
        var name = point.data.name;
        showTip(data.event, boxTable(numbers[name], cfg.units[plot.activeDatasetIdx], name,
                                     (point.data.marker || {}).color));
      } else {
        showTip(data.event, lengthTable(numbers, point.x, function (group) {
          var trace = (div.data || []).filter(function (t) { return t.legendgroup === group && t.showlegend !== false; })[0];
          return trace && trace.line ? trace.line.color : '';
        }));
      }
    });
    div.on('plotly_unhover', hideTip);
    div.addEventListener('mouseleave', hideTip);
  }

  function initHovers() {
    document.querySelectorAll('div.rm-hover').forEach(function (box) {
      var anchor = box.dataset.anchor, kind = box.dataset.kind;
      var plot = window.mqc_plots[anchor];
      if (!plot || typeof plot.buildTraces !== 'function' || plot.rmWrapped) { return; }
      var cfg = decode(box.dataset.config);
      var build = plot.buildTraces;
      plot.rmWrapped = true;
      plot.buildTraces = function () {
        var traces = build.call(plot);
        traces.forEach(function (trace) { trace.hoverinfo = 'none'; delete trace.hovertemplate; });   // a template wins over hoverinfo
        if (kind === 'lines') { band(traces); }
        setTimeout(function () { listen(document.getElementById(anchor), plot, kind, cfg); }, 0);
        return traces;
      };
      if (plot.rendered) { window.renderPlot(anchor); }
    });
  }

  function initColourSelector(tries) {
    var box = document.querySelector('div.rm-colour-by');
    if (!box) { return; }
    if (!(window.mqc_plots && window.apply_mqc_highlights && window.make_colorsamples_filter)) {
      if (tries < 200) {
        setTimeout(function () { initColourSelector(tries + 1); }, 100);
      } else {                                  // MultiQC's report scripts changed (written for MultiQC 1.35)
        box.textContent = 'Colour samples by: not available in this report (it needs the scripts of MultiQC 1.35); '
          + 'the toolbox\u2019s Highlight tab can colour samples instead.';
      }
      return;
    }
    initHovers();
    var info = decode(box.dataset.config);
    var label = document.createElement('label');
    label.className = 'rm-setting-label';
    label.textContent = 'Colour samples by:';
    var select = document.createElement('select');
    select.className = 'form-select form-select-sm rm-colour-select';
    ['(none)'].concat(Object.keys(info.columns)).forEach(function (name, i) {
      var option = document.createElement('option');
      option.value = i === 0 ? '' : name;
      option.textContent = name;
      select.appendChild(option);
    });
    select.value = info.first;
    var key = document.createElement('span');
    key.className = 'rm-colour-key';
    box.appendChild(label);
    box.appendChild(select);
    box.appendChild(key);
    select.addEventListener('change', function () { colourSamples(info, select.value, key); });
    colourSamples(info, select.value, key);
  }
  // after MultiQC's own start-up (jQuery ready handlers: tables, toolbox, saved settings), so that the tables
  // listen already when the first colours are applied
  document.addEventListener('DOMContentLoaded', function () {
    $(function () { setTimeout(function () { initColourSelector(0); }, 0); });
  });
})();
