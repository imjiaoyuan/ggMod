/* ===========================================================================
   ggMod WebUI — client-side behavior
   Viewport capture, responsive drawer, keyboard shortcuts, clipboard copy.
   Pure vanilla JS; no dependencies.
   =========================================================================== */

(function () {
  "use strict";

  function debounce(fn, ms) {
    var t;
    return function () {
      clearTimeout(t);
      t = setTimeout(fn, ms);
    };
  }

  // --- 1. container size capture -> R (responsive render device) -----------
  var canvasEl = document.getElementById("canvas-container");
  function reportSize() {
    if (!canvasEl) return;
    var w = canvasEl.clientWidth || 960;
    var h = canvasEl.clientHeight || window.innerHeight || 900;
    if (window.Shiny && Shiny.setInputValue) {
      Shiny.setInputValue("vw_w", w, { priority: "event" });
      Shiny.setInputValue("vw_h", h, { priority: "event" });
    }
  }
  if (canvasEl && window.ResizeObserver) {
    new ResizeObserver(debounce(reportSize, 80)).observe(canvasEl);
  }
  window.addEventListener("resize", debounce(reportSize, 120));
  window.addEventListener("load", reportSize);
  if (window.Shiny) {
    $(document).on("shiny:connected", reportSize);
  }

  // --- 2. responsive breakpoint: drawer panel below 1200px ------------------
  function applyBreakpoint() {
    var wide = window.innerWidth >= 1200;
    document.body.classList.toggle("wide", wide);
  }
  window.addEventListener("resize", debounce(applyBreakpoint, 60));
  applyBreakpoint();

  var panelBtn = document.getElementById("btn_panel");
  if (panelBtn) {
    panelBtn.addEventListener("click", function () {
      document.body.classList.toggle("panel-open");
    });
  }

  // --- 3. Ctrl/Cmd+Enter -> EXECUTE -----------------------------------------
  document.addEventListener("keydown", function (e) {
    if ((e.ctrlKey || e.metaKey) && e.key === "Enter") {
      var btn = document.getElementById("btn_execute");
      if (btn) { e.preventDefault(); btn.click(); }
    }
  });

  // --- 4. COPY R CODE -------------------------------------------------------
  var copyBtn = document.getElementById("btn_copy");
  if (copyBtn) {
    copyBtn.addEventListener("click", function () {
      var pre = document.getElementById("code_block");
      if (!pre) return;
      var text = (pre.textContent || pre.innerText || "").trim();
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(
          function () { flashCopy("copied"); },
          function () { fallbackCopy(pre); }
        );
      } else {
        fallbackCopy(pre);
      }
    });
  }

  function fallbackCopy(pre) {
    var sel = window.getSelection();
    var range = document.createRange();
    range.selectNodeContents(pre);
    sel.removeAllRanges();
    sel.addRange(range);
    try {
      document.execCommand("copy");
      flashCopy("copied");
    } catch (err) { flashCopy("copy failed"); }
    sel.removeAllRanges();
  }

  function flashCopy(msg) {
    if (!copyBtn) return;
    var old = copyBtn.textContent;
    copyBtn.textContent = "[" + msg.toUpperCase() + "]";
    setTimeout(function () { copyBtn.textContent = old; }, 1200);
  }

  // (status banner colors are applied server-side via renderUI class)
})();
