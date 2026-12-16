// Footer year. Everything else on the page is static; the simulation lives in sim.js.
const year = document.getElementById('year');
if (year) year.textContent = String(new Date().getFullYear());
