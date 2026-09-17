/* ===========================================================================
   ggMod WebUI — client-side behavior
   Viewport capture, tab switching, collapsible groups, drag-reorder,
   R syntax highlighting, keyboard shortcuts, clipboard copy.
   Pure vanilla JS; no external dependencies.
   =========================================================================== */

(function () {
  "use strict";

  function debounce(fn, ms) {
    var t;
    return function () { clearTimeout(t); setTimeout(fn, ms); };
  }

  function $(sel, root) { return (root || document).querySelector(sel); }
  function $all(sel, root) { return Array.prototype.slice.call((root || document).querySelectorAll(sel)); }

  // --- 1. container size capture -> R (responsive render device) -----------
  function reportSize() {
    var el = document.getElementById("canvas-container");
    if (!el || !window.Shiny || !Shiny.setInputValue) return;
    Shiny.setInputValue("vw_w", el.clientWidth || 960, { priority: "event" });
    Shiny.setInputValue("vw_h", el.clientHeight || window.innerHeight || 900, { priority: "event" });
  }
  var canvasEl = document.getElementById("canvas-container");
  if (canvasEl && window.ResizeObserver) {
    new ResizeObserver(debounce(reportSize, 80)).observe(canvasEl);
  }
  window.addEventListener("resize", debounce(reportSize, 120));
  window.addEventListener("load", reportSize);
  if (window.Shiny && window.jQuery) {
    jQuery(document).on("shiny:connected", reportSize);
  }

  // --- 2. inspector tabs / console tabs (delegated, DOM is re-rendered) -----
  document.addEventListener("click", function (e) {
    var tab = e.target.closest ? e.target.closest(".itab") : null;
    if (tab) {
      var card = tab.closest(".inspector-card");
      $all(".itab", card).forEach(function (t) { t.classList.remove("active"); });
      tab.classList.add("active");
      $all(".ipane", card).forEach(function (p) {
        p.classList.toggle("active", p.getAttribute("data-pane") === tab.getAttribute("data-pane"));
      });
      // the tab strip is server-rendered and may be raised again (file added);
      // remember the open tab so the re-render reopens the same one
      if (window.Shiny && window.Shiny.setInputValue) {
        Shiny.setInputValue("inspector_pane", tab.getAttribute("data-pane"),
                             { priority: "event" });
      }
      return;
    }
    var ctab = e.target.closest ? e.target.closest(".ctab") : null;
    if (ctab) {
      var con = ctab.closest(".console");
      $all(".ctab", con).forEach(function (t) { t.classList.remove("active"); });
      ctab.classList.add("active");
      $all(".cpane", con).forEach(function (p) {
        p.classList.toggle("active", p.id === "pane_" + ctab.getAttribute("data-pane"));
      });
      return;
    }
    // console collapse toggle: shrink to the tab strip (the canvas re-measures
    // itself through the ResizeObserver)
    if (e.target.closest && e.target.closest("#console_collapse")) {
      var cons = e.target.closest(".console");
      if (cons) cons.classList.toggle("collapsed");
      return;
    }
    // collapsible track groups
    var head = e.target.closest ? e.target.closest(".trk-head") : null;
    if (head) {
      head.parentElement.classList.toggle("open");
      return;
    }
  });

  // --- 3. Add Data / inspector visibility -----------------------------------
  function isNarrow() { return window.matchMedia("(max-width: 1249px)").matches; }
  document.addEventListener("click", function (e) {
    if (e.target.closest && e.target.closest("#btn_adddata")) {
      document.body.classList.remove("noright");
      document.body.classList.add("showright");
      var dataTab = $('.inspector-card .itab[data-pane="data"]');
      if (dataTab) dataTab.click();
      reportSize();
      return;
    }
    if (e.target.closest && e.target.closest("#inspector_close")) {
      if (isNarrow()) document.body.classList.remove("showright");
      else document.body.classList.toggle("noright");
      setTimeout(reportSize, 260);
    }
  });

  // --- 4. View by Region/Gene: dim the inactive control group ---------------
  document.addEventListener("change", function (e) {
    var t = e.target;
    if (t && t.name === "viewby") {
      var gene = t.value === "Gene" && t.checked;
      var rg = $(".tb-region"), gn = $(".tb-gene");
      if (rg) rg.classList.toggle("dim", gene);
      if (gn) gn.classList.toggle("dim", !gene);
    }
  });

  // --- 4b. per-file track tab follows its sample-name field ----------------
  // The inspector is deliberately not re-rendered while a field is being typed
  // into (that would drop focus), so the tab title is repainted here instead:
  // tcfg_label_<n> -> the n-th file tab.
  document.addEventListener("input", function (e) {
    var t = e.target;
    if (!t || !t.id) return;
    var m = /^tcfg_label_(\d+)$/.exec(t.id);
    if (!m) return;
    var tab = document.querySelector('.inspector-card .itab[data-pane="file' + m[1] + '"]');
    if (!tab) return;
    var name = t.value.trim() || t.placeholder || t.id;
    tab.textContent = name;
    tab.title = name;
  });

  // --- 5. track order drag & reorder -> Shiny -------------------------------
  var dragRow = null;
  document.addEventListener("dragstart", function (e) {
    var row = e.target.closest ? e.target.closest('.ord-row[draggable="true"]') : null;
    if (!row) return;
    dragRow = row;
    row.classList.add("dragging");
    try { e.dataTransfer.setData("text/plain", row.getAttribute("data-name")); } catch (err) {}
    e.dataTransfer.effectAllowed = "move";
  });
  document.addEventListener("dragover", function (e) {
    if (!dragRow) return;
    var row = e.target.closest ? e.target.closest('.ord-row[draggable="true"]') : null;
    if (!row || row === dragRow || row.getAttribute("data-group") !== dragRow.getAttribute("data-group")) return;
    e.preventDefault();
    e.dataTransfer.dropEffect = "move";
    var rect = row.getBoundingClientRect();
    var before = (e.clientY - rect.top) < rect.height / 2;
    row.parentNode.insertBefore(dragRow, before ? row : row.nextSibling);
  });
  document.addEventListener("drop", function (e) {
    if (!dragRow) return;
    e.preventDefault();
  });
  document.addEventListener("dragend", function () {
    if (!dragRow) return;
    dragRow.classList.remove("dragging");
    dragRow = null;
    emitOrder();
  });

  function emitOrder() {
    var list = document.getElementById("track_order");
    if (!list || !window.Shiny || !Shiny.setInputValue) return;
    var first = list.querySelector('.ord-row[draggable="true"]');
    if (!first) return;
    var group = first.getAttribute("data-group");
    var files = $all('.ord-row[draggable="true"]', list)
      .filter(function (r) { return r.getAttribute("data-group") === group; })
      .map(function (r) { return r.getAttribute("data-name"); });
    Shiny.setInputValue("reorder",
      JSON.stringify({ group: group, files: files }), { priority: "event" });
  }

  // --- 6. Ctrl/Cmd+Enter -> Go (execute) -------------------------------------
  document.addEventListener("keydown", function (e) {
    if ((e.ctrlKey || e.metaKey) && e.key === "Enter") {
      var btn = document.getElementById("btn_go");
      if (btn) { e.preventDefault(); btn.click(); }
    }
  });

  // --- 7. COPY R CODE (delegated: survives any re-render, zero polling) -----
  function codeText() {
    var raw = document.getElementById("code_raw");
    if (raw) return (raw.textContent || "").trim();
    var pre = document.getElementById("code_block");
    return pre ? (pre.textContent || "").trim() : "";
  }
  function flashCopy(msg) {
    var b = document.getElementById("btn_copy");
    if (!b) return;
    var label = b.querySelector(".btn-label");
    if (!label) return;
    var old = label.textContent;
    label.textContent = msg;
    setTimeout(function () { label.textContent = old; }, 1200);
  }

  // --- 8. R syntax highlighting for the code console ------------------------
  var TOK_RE = /("(?:\\.|[^"\\])*"|'(?:\\.|[^'\\])*')|(#[^\n]*)|\b(TRUE|FALSE|NULL|NA|NA_integer_|NA_real_|NaN|Inf|function|if|else|for|while|in|repeat|next|break)\b|\b(\d+(?:\.\d+)?(?:e[+-]?\d+)?)\b|([A-Za-z_][\w.]*)::|([A-Za-z_][\w.]*)(?=\s*\()/g;

  function esc(s) {
    return s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }
  function highlightLine(line) {
    var out = "", last = 0, m;
    TOK_RE.lastIndex = 0;
    while ((m = TOK_RE.exec(line)) !== null) {
      out += esc(line.slice(last, m.index));
      if (m[1]) out += '<span class="tok-str">' + esc(m[1]) + "</span>";
      else if (m[2]) out += '<span class="tok-cmt">' + esc(m[2]) + "</span>";
      else if (m[3]) out += '<span class="tok-kw">' + esc(m[3]) + "</span>";
      else if (m[4]) out += '<span class="tok-num">' + esc(m[4]) + "</span>";
      else if (m[5]) out += '<span class="tok-ns">' + esc(m[5]) + "::</span>";
      else if (m[6]) out += '<span class="tok-fn">' + esc(m[6]) + "</span>";
      last = m.index + m[0].length;
      if (m[0].length === 0) TOK_RE.lastIndex++;
    }
    out += esc(line.slice(last));
    return out;
  }

  function renderCode() {
    var raw = document.getElementById("code_raw");
    var block = document.getElementById("code_block");
    if (!raw || !block) return;
    var text = raw.textContent || "";
    var lines = text.replace(/\n$/, "").split("\n");
    if (lines.length === 1 && lines[0] === "") lines = [];
    var html = lines.map(function (l, i) {
      return '<div class="cl"><span class="ln">' + (i + 1) +
        '</span><span class="lc">' + (highlightLine(l) || " ") + "</span></div>";
    }).join("");
    block.innerHTML = html;
  }
  if (window.Shiny && window.jQuery) {
    jQuery(document).on("shiny:value", function (e) {
      if (e.target && e.target.id === "code_block") setTimeout(renderCode, 0);
    });
  }
  window.addEventListener("load", renderCode);

  // --- 9. busy feedback: progress cursor while a run is executing -----------
  var banner = document.getElementById("banner");
  if (banner && window.MutationObserver) {
    var syncBusy = function () {
      document.body.classList.toggle("busy", !!banner.querySelector(".status-running"));
    };
    new MutationObserver(syncBusy).observe(banner,
      { childList: true, subtree: true, attributes: true, attributeFilter: ["class"] });
    syncBusy();
  }

  // --- 10. delegated Copy click ---------------------------------------------
  document.addEventListener("click", function (e) {
    if (!(e.target.closest && e.target.closest("#btn_copy"))) return;
    var text = codeText();
    if (!text) return;
    if (navigator.clipboard && navigator.clipboard.writeText) {
      navigator.clipboard.writeText(text).then(
        function () { flashCopy("copied"); },
        function () { flashCopy("copy failed"); });
    } else { flashCopy("use Ctrl+C"); }
  });

  // --- 11. "Add data" menu + field highlight --------------------------------
  // The menu replaces the old always-present track rows: pick a data type and
  // only then is its inspector group focused.
  // target -> inspector pane + field to focus (pane ids must match the server's
  // render_panes() ids for the mode the target belongs to)
  var ADD_TARGETS = {
    bw_files:      { pane: "global",       sel: "#bw_files" },
    bam_files:     { pane: "data",         sel: "#bam_files" },
    bw_bed_files:  { pane: "global",       sel: "#bw_bed_files" },
    bw_link_files: { pane: "global",       sel: "#bw_link_files" },
    bw_ht_matrix:  { pane: "global",       sel: "#bw_ht_matrix" },
    motif:         { pane: "data",         sel: "#ref_fasta" },
    cytoband:      { pane: "appearance",   sel: "#chr_axis" },
    annot:         { pane: "global",       sel: "#annot_mode" }
  };

  function showInspectorPane(name) {
    var tab = document.querySelector('.inspector-card .itab[data-pane="' + name + '"]');
    if (tab && !tab.classList.contains("active")) tab.click();
  }

  function closeAddMenu() {
    var wrap = document.querySelector(".adddata-wrap");
    if (wrap) wrap.classList.remove("open");
  }

  document.addEventListener("click", function (e) {
    var btn = e.target.closest && e.target.closest("#btn_adddata");
    var item = e.target.closest && e.target.closest(".adddata-item");
    if (btn) {
      var wrap = btn.closest(".adddata-wrap");
      var open = wrap.classList.toggle("open");
      if (open) {
        var menu = wrap.querySelector(".adddata-menu");
        var r = btn.getBoundingClientRect();
        menu.style.left = r.left + "px";
        menu.style.top = (r.bottom + 4) + "px";
        menu.style.width = r.width + "px";
      }
      return;
    }
    if (item) {
      var val = item.getAttribute("data-add");
      closeAddMenu();
      if (window.Shiny && val) {
        window.Shiny.setInputValue("add_data_target", val, { priority: "event" });
      }
      return;
    }
    if (!(e.target.closest && e.target.closest(".adddata-wrap"))) closeAddMenu();
  });

  function flashTarget(sel) {
    var el = document.querySelector(sel);
    if (!el) return;
    var box = el.closest(".form-group") || el;
    box.classList.remove("ggmod-flash");
    void box.offsetWidth;           // restart the animation
    box.classList.add("ggmod-flash");
    box.scrollIntoView({ block: "center", behavior: "smooth" });
    window.setTimeout(function () { box.classList.remove("ggmod-flash"); }, 1800);
  }

  // Reveal the left-panel group an "Add Data" choice belongs to: it is where
  // the upload control for that data source lives.
  function flashGroup(id) {
    var g = document.getElementById(id);
    if (!g) return;
    g.classList.add("open");
    g.classList.remove("ggmod-flash");
    void g.offsetWidth;
    g.classList.add("ggmod-flash");
    var lp = document.querySelector(".leftpanel");
    if (lp) lp.scrollTop = Math.max(0, g.offsetTop - lp.offsetTop - 8);
    window.setTimeout(function () { g.classList.remove("ggmod-flash"); }, 1800);
  }

  // the menu is fixed, so close it as soon as the panel moves under it
  var lp = document.querySelector(".leftpanel");
  if (lp) lp.addEventListener("scroll", closeAddMenu, { passive: true });

  if (window.Shiny && window.Shiny.addCustomMessageHandler) {
    window.Shiny.addCustomMessageHandler("ggmod_highlight", function (msg) {
      // the server sends {target, group}: `target` focuses the inspector field,
      // `group` reveals the left-panel track group (with its upload control)
      var target = (msg && typeof msg === "object") ? msg.target : msg;
      var group  = (msg && typeof msg === "object") ? msg.group : null;
      // the panel re-renders after a mode switch, so wait for it
      window.setTimeout(function () {
        var t = ADD_TARGETS[target];
        if (t) {
          showInspectorPane(t.pane);
          flashTarget(t.sel);
        }
        if (group) flashGroup(group);
      }, 450);
    });
  }

  // --- 12. keep plots sized when panels toggle --------------------------------
  window.addEventListener("transitionend", debounce(reportSize, 60));
})();
