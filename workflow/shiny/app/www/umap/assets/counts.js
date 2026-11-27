/* Presentation only. Source counts are always those of the frozen viewer. */
(() => {
  "use strict";
  const selected = document.getElementById("selected-n");
  const total = document.getElementById("total-n");
  const tr=(key,params)=>window.AtlasI18n?.t(key,params) ?? key;
  if (!selected || !total) return;
  const selectedLabel = selected.parentElement.querySelector("span");
  const totalLabel = total.parentElement.querySelector("span");
  if (!selectedLabel || !totalLabel) return;
  selectedLabel.removeAttribute("data-i18n");
  totalLabel.removeAttribute("data-i18n");
  const selectors = ["model", "tissue", "cohort", "major", "detail"]
    .map(id => document.getElementById(id)).filter(Boolean);
  total.parentElement.classList.add("count-base");
  const readCount = node => {
    const text = node.textContent.trim().replace(/[,\s]/g, "");
    return /^\d+$/.test(text) ? Number(text) : null;
  };
  const write = (node, value) => {
    if (node.textContent !== value) node.textContent = value;
  };
  function update() {
    const n = readCount(selected);
    const base = readCount(total);
    const species = document.getElementById("human")?.getAttribute("aria-pressed") === "true" ? "Human" : "Mouse";
    const hasFilter = selectors.some(s => !s.closest("[hidden]") && s.value && s.value !== "*");
    const full = n !== null && base !== null && n === base && !hasFilter;
    write(selectedLabel, full ? tr("{species} atlas cells",{species:tr(species)}) : tr("Selected cells"));
    write(totalLabel, tr("{species} atlas total",{species:tr(species)}));
    total.parentElement.hidden = full;

  }
  const observer = new MutationObserver(update);
  const contentOptions = {childList:true, subtree:true, characterData:true};
  for (const node of [selected, total]) observer.observe(node, contentOptions);
  for (const id of ["mouse", "human"]) {
    const button = document.getElementById(id);
    if (button) observer.observe(button, {attributes:true, attributeFilter:["aria-pressed"]});
  }
  window.addEventListener("atlas:languagechange",update);
  update();
})();
