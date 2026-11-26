# Scoop check b, 2026-11-26 (~15:30-16:00 UTC): the optical return was already reported

Made with AI agents working in MV2's name.

**Finding: the first part of this test is scooped.** The optical rebrightening of AT2021aeuk in 2026 was reported
before this repository existed:

- **Wang, Y., Wang, T., Jiang, N., Huang, S., Wang, C., Wu, M., Zhu, J., Lin, J. 2026, Transient Name Server
  AstroNote 2026-154**, "We report the rebrightening of the RNT AT2021aeuk detected by WFST" (the Wide Field
  Survey Telescope). Seen only through its citation (ref. [125]) in the next item; the TNS page returns HTTP 403 to
  our client, so its date, amplitude and photometry are unread.
- **Huang, S., Wang, T., Jiang, N., et al. 2026, arXiv:2609.08737** (v1 2026-09-09), "A Unified Timescale Relation
  for Quasi-Periodic Eruptions and Repeated Nuclear Transients", Sec. III.2: "AT 2021aeuk exhibited a new optical
  flare whose occurrence time is also consistent with the predicted recurrence window" (citing the AstroNote).
  Their Table 1 still uses only the 2019 and 2023 flares.

Why the first check missed it: the arXiv API query `all:AT2021aeuk` matches titles and abstracts only; the
2609.08737 abstract does not name the source, and AstroNotes are not indexed by the web search used. Lesson
recorded in the field playbook: search full text (arXiv HTML via web search, citing papers) and TNS AstroNote
citations before freezing a test.

Searches this time:
1. Web search `AT2021aeuk third flare 2026` -> arXiv:2609.08737 (found the citation).
2. arXiv HTML of 2609.08737, body and reference list (refs [113], [125]).
3. Web search `"AT2021aeuk" WFST rebrightening AstroNote`: no copy of the AstroNote text.
4. Web search `AT 2021aeuk X-ray dip third flare Swift 2026 rebrightening WFST`: no report of 2026 X-ray data,
   UV photometry, or a test of the X-ray dip.
5. Quintin et al. 2025 (arXiv:2511.19016) Table 2 lists AT2021aeuk's "next" peak as Oct. 2026 (prediction only).

**Consequence.** "First to see the third return" is not ours: Wang et al. (WFST) reported it. What remains
unpublished, as far as these searches show:
- an independent ultraviolet measurement of the 2026 flare (strength relative to 2019 and 2023, timing against
  the strictly periodic date), which the frozen UVOT test (PREREGISTRATION.md) still delivers; and
- **whether the X-ray "V-shaped" dip that followed the 2023 optical peak by 39.9 days (Sun et al. 2025) came
  back.** That is the sharper physical test of the stream-collision picture, and it is added, before any 2026
  X-ray data were looked at, in AMENDMENT-2026-11-26-xray.md.

Credit for the 2026 detection goes to Wang et al. (WFST); any article will say so in its first paragraph.
