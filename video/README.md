# Demo video build

The BrakeCheck demo video (1920x1080) is built programmatically from live
captured binary outputs, PIL diagrams, and ffmpeg assembly. This folder tracks
the capture script, narration script, frame renderer, assembler, and captured
text inputs so every panel can be audited and reproduced.

## Files

- `brakecheck-demo-script.md`: 10-beat narration script and rubric alignment.
- `scratch/capture_outputs.py`: runs `../target/release/brakecheck-cli` against
  the shipped `../store` (and a temporary copy for write-back beats) to capture
  all verbatim CLI and MCP text/JSON files into `scratch/`.
- `scratch/build_frames.py`: renders one 1920x1080 PNG frame per narration
  sentence (18 narrated frames, including a dedicated full-screen 4-layer
  Cypher card on `s12` followed by the live result table on `s13`), with PIL
  signaling diagrams, Relate schema graphs, and automatic caption-overflow
  checks.
- `scratch/synthesize_audio.py`: synthesizes `audio/contest/s00.mp3..s17.mp3` via
  Cartesia Sonic-3 (`CARTESIA_API_KEY`) using per-sentence emotion/speed cues
  and spoken-only pronunciation normalization (keeping captions verbatim).
- `scratch/assemble.py`: builds `brakecheck-demo.mp4` (1920x1080, `libx264` +
  `aac`) either from TTS audio chunks in `audio/contest/s00.mp3..s17.mp3` or in
  self-timed silent preview mode (`--silent`).
- `scratch/sentences.json` and `scratch/sentences.txt`: the 18 narration
  sentences (one per segment).

## Rebuild

From the repository root, build the release binary first, then run the video
pipeline from `video/`:

```bash
cargo build --release --locked
cd video
python3 scratch/capture_outputs.py   # refresh verbatim binary outputs
python3 scratch/build_frames.py      # render 1920x1080 PNG panels into frames/

# Option A: synthesize narration via Cartesia Sonic-3 and assemble narrated mp4
python3 scratch/synthesize_audio.py  # uses CARTESIA_API_KEY
python3 scratch/assemble.py

# Option B: assemble a timed silent preview mp4 immediately (no API key needed)
python3 scratch/assemble.py --silent
```

Needs Python 3 with Pillow (`PIL`) and `ffmpeg` / `ffprobe` on `PATH`.
Generated folders (`audio/`, `frames/`, `trimmed/`, `segments/`, `*.mp4`) are
gitignored.

The contest cut opens with the eczema question and ends with the project link.
The [script](brakecheck-demo-script.md) includes the sources for the medical
context and reading list. The open-access count reflects one live lookup.
Recheck it before updating that card. Cartesia uses paid credits only for
narration. You can reuse local audio or build the silent preview for free.
