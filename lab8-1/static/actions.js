/* Alignment actions: copy to clipboard and download as .txt.
 * The text comes from <textarea id="alignment-plain">, written by app.py.
 */
(function () {
  var src = document.getElementById("alignment-plain");
  if (!src) return;

  var copyBtn = document.getElementById("copy-alignment");
  var dlBtn = document.getElementById("download-alignment");
  var status = document.getElementById("action-status");

  function say(msg) {
    if (status) status.textContent = msg;
  }

  // Fallback for browsers or pages without the async clipboard API.
  function copyWithSelection() {
    var ok = false;
    try {
      src.focus();
      src.select();
      ok = document.execCommand("copy");
    } catch (err) {
      ok = false;
    }
    say(ok ? "Alignment copied." : "Copy failed. Select the alignment text on the page and copy it.");
  }

  if (copyBtn) {
    copyBtn.addEventListener("click", function () {
      if (navigator.clipboard && window.isSecureContext) {
        navigator.clipboard.writeText(src.value).then(
          function () { say("Alignment copied."); },
          copyWithSelection
        );
      } else {
        copyWithSelection();
      }
    });
  }

  if (dlBtn) {
    dlBtn.addEventListener("click", function () {
      var blob = new Blob([src.value], { type: "text/plain;charset=utf-8" });
      var url = URL.createObjectURL(blob);
      var a = document.createElement("a");
      a.href = url;
      a.download = "alignment.txt";
      document.body.appendChild(a);
      a.click();
      a.remove();
      setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
      say("Saved alignment.txt.");
    });
  }
})();
