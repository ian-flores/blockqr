// All three programs are readable in the HTML when JavaScript is disabled.
(function () {
  const choices = document.querySelector(".choices");
  const buttons = choices.querySelectorAll("button");
  const status = document.getElementById("home-status");

  function selectExample(selected) {
    for (const button of buttons) {
      const panel = document.getElementById(button.getAttribute("aria-controls"));
      panel.hidden = button !== selected;
      button.setAttribute("aria-pressed", String(button === selected));
    }
  }

  for (const button of buttons) {
    button.addEventListener("click", function () {
      selectExample(button);
      status.textContent = "Showing " + button.firstChild.textContent.trim() + " code.";
    });
  }
  selectExample(buttons[0]);
  choices.hidden = false;

  for (const button of document.querySelectorAll("[data-copy]")) {
    const code = document.getElementById(button.dataset.copy);
    const label = button.previousElementSibling.textContent;
    button.setAttribute("aria-label", "Copy R code for " + label);
    button.hidden = false;
    let reset;
    button.addEventListener("click", async function () {
      clearTimeout(reset);
      try {
        await navigator.clipboard.writeText(code.textContent);
        button.textContent = "Copied";
        status.textContent = label + " copied.";
      } catch {
        // On insecure origins or with clipboard permission blocked, select
        // only the program so the standard Copy command still works.
        window.getSelection().selectAllChildren(code);
        button.textContent = "Selected";
        status.textContent = "R code selected. Use your device's Copy command.";
      }
      reset = setTimeout(function () { button.textContent = "Copy"; }, 2000);
    });
  }
})();
