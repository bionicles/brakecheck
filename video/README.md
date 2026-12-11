# Demo video build

The 108-second demo video (1920x1080) was built in code, not
screen-recorded. This folder is that build: the scripts, the narration
script, and the captured outputs the panels were rendered from.

- `brakecheck-demo-script.md`: the narration script, beat by beat.
- `scratch/build_frames.py`: renders one 1920x1080 panel image per
  narration sentence with PIL. Every terminal panel is verbatim
  captured output of the shipped binary, not retyped: the demo run is
  `scratch/demo-writeback.txt` and the `--help` text is
  `scratch/help.txt`.
- `scratch/assemble.py`: trims each narration chunk, builds one mp4
  segment per sentence (its panel image plus its audio), and
  concatenates the segments into `brakecheck-demo.mp4` with ffmpeg.
- `scratch/sentences.json` and `scratch/sentences.txt`: the narration
  sentences the frames and audio were built from, one per segment.

The narration audio is not made by these scripts. One chunk per
sentence was synthesized beforehand (voice `avocado_v2:MAI_03`, speed
100) and placed in `audio/`; `assemble.py` picks the chunks up from
there. The audio chunks, the rendered frames, the segments, and the
finished mp4 are generated output and are not tracked in this repo.
This folder tracks the code and its text inputs, so the build can be
re-run and audited.

Rebuild: put the narration chunks in `audio/`, then from this folder
run `python3 scratch/build_frames.py` followed by
`python3 scratch/assemble.py`. Needs Python 3 with PIL and ffmpeg on
the path.
