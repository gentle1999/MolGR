// Reveal a linked rule even when it is nested inside other disclosures.
function openLinkedRule() {
  const rule = document.getElementById(location.hash.slice(1))
  if (!rule || !rule.matches("summary[id^='rule-']")) return
  let disclosure = rule.closest("details")
  while (disclosure) {
    disclosure.open = true
    disclosure = disclosure.parentElement.closest("details")
  }
  rule.scrollIntoView()
}

window.addEventListener("hashchange", openLinkedRule)
window.addEventListener("DOMContentLoaded", openLinkedRule)
