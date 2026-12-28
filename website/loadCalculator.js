// Loads the data files of the web site, always all of them and in full, so that the server cannot tell one flight from another, and gives the page its local calculation.
"use strict";
const loading = (async () => {
  const read = async (name, form) => { const answer = await fetch("data/" + name); if (!answer.ok) throw new Error(`cannot load ${name}`); return answer[form](); };
  const [models, weather, airports, tables, cutoffs] = await Promise.all([read("models.json", "json"), read("weather.json", "json"), read("airports.json", "json"), read("models.bin", "arrayBuffer"), read("cutoffs.bin", "arrayBuffer")]);
  return createCalculator(models, weather, airports, new Float32Array(tables), new Uint16Array(cutoffs));
})();
loading.catch(() => {}); // the page reports the problem when a flight is computed
window.calculateLocally = async fields => { try { return (await loading)(fields); } catch (problem) { return { error: problem.message }; } };
