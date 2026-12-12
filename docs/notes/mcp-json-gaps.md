# Missing MCP/JSON features for the three-stage separation model

Status of the JSON export (`three_stage_core_100pct.json`):
- Runs through MCP `runProcess`: status success, quality gate passed, no errors. Forward references to Recycle outlets (`LP Recycle.out`, `IP Recycle.out`) are accepted.
- Covers: feed, three separators with liquid and gas outlets, two let-down valves, two suction mixers, two compressors (polytropic efficiency 0.78), two aftercoolers, two scrubbers, two splitters, two anti-surge coolers, two recycles, export mixer.
- Not included: the condensate stabiliser (unresolved, see below), compressor maps, anti-surge controllers, control loops, safety functions, dynamic settings.
- Splits are set to 0 (100% feed, no recycle needed). Recycle split fractions for other feed rates come from the Python controller (`recycle.py`) and must be entered by hand until the JSON side can solve them.

## Gaps to add to NeqSim MCP/JSON

1. Compressor performance map in JSON: speed lines (flow, head, efficiency) and a surge line. Python chart generation failed or did not apply the chart (status NO_CHART). JSON must accept the map and report the chart status.
2. Anti-surge controller in JSON: surge control factor, control line, recycle valve, and outputs for surge margin, recycle flow requested, and surge cycle count. The JSON export currently has no key for this.
3. Recycle split controller: the JSON splitter takes fixed split factors. A controller that sets the recycle fraction from a control target (suction flow vs control line) is needed to close the loops inside JSON.
4. Per-stream outputs from runProcess: the current report returns only the feed stream. Need flow, T, P, phase fractions and composition for every stream, including stage outlets, scrubber liquids and recycle streams.
5. Valve sizing: Cv or Kv and opening, with a utilisation output. Without it the let-down valves report 100% opening.
6. Cooler duty and outlet temperature in the report, for the aftercoolers and anti-surge coolers.
7. Separator geometry: a length setter in JSON (only internal diameter works today), with level and holdup outputs.
8. Condensate stabiliser: a column model (or a documented flash-plus-reboiler approximation) in JSON. The current flash stand-in does not close the overall mass balance when its overhead gas is recycled, so it is excluded from this export.
9. Dynamic run (`runDynamic`) with a pressure ramp, a trip setpoint and trip action (for example close the HP inlet ESDV at 63 bara), and a feed flow schedule. Needed for the overpressure case.
10. Dynamic run topology: recycle loops, scrubbers, compressors and controllers. The Python transient run gave flows that jumped to new steady values with separator levels held at 0.5 m, so it is not a true transient yet.
11. Link from the process to the relief and SIS tools: PSV loads and SIF trip points should come from the process JSON, not be re-entered by hand. The overpressure case currently uses hand-entered load (6,848 kg/h gas at 60 bara).
12. Fire-case relief load (`fireHeatInput` wetted area) linked to the vessel geometry.

## Verification notes

- Mass balance at 100% feed in the Python model (no stabiliser) closed: oil + scrubber liquid + export gas = feed.
- With the stabiliser block, the Python balance did not close (oil 38,389 + stabilised condensate 789 + export 60,277 = 99,455 kg/h against 50,000 kg/h feed). Unresolved.
- MCP runProcess report does not return stage flows, so the JSON export cannot yet be checked for mass balance through MCP alone.
