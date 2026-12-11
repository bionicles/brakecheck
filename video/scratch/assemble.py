#!/usr/bin/env python3
"""Assemble the BrakeCheck demo mp4 from per-sentence images + TTS audio.

1. Trim head/tail silence from each TTS chunk (silenceremove).
2. Segment duration = trimmed speech + 0.30s gap (last segment +0.80s tail).
3. One mp4 segment per sentence (still image + its audio), then concat.
Output: brakecheck-demo.mp4 (1920x1080, libx264 + aac).
"""
import glob, json, os, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
os.makedirs("trimmed", exist_ok=True)
os.makedirs("segments", exist_ok=True)

def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print("FAILED:", " ".join(cmd)); print(r.stderr[-2000:]); sys.exit(1)
    return r

def dur(f):
    out = subprocess.check_output(["ffprobe", "-v", "error", "-show_entries",
        "format=duration", "-of", "csv=p=0", f], text=True)
    return float(out.strip())

files = sorted(glob.glob("audio/s*.mp3"))
assert len(files) == 30, f"expected 30 audio chunks, got {len(files)}"
seg_durs = []
for i, f in enumerate(files):
    n = os.path.basename(f)
    t = f"trimmed/{n}"
    run(["ffmpeg", "-y", "-v", "error", "-i", f, "-af",
         "silenceremove=start_periods=1:start_threshold=-40dB,"
         "areverse,silenceremove=start_periods=1:start_threshold=-40dB,areverse",
         "-c:a", "libmp3lame", "-b:a", "160k", t])
    d = dur(t)
    gap = 0.50 if i == len(files) - 1 else 0.20
    seg_durs.append(d + gap)
    print(f"{n}: speech {d:.2f}s -> segment {d + gap:.2f}s")

total = sum(seg_durs)
print(f"TOTAL video duration: {total:.2f}s")

for i, f in enumerate(files):
    n = os.path.basename(f).replace(".mp3", "")
    img = f"frames/img_{n}.png"
    seg = f"segments/seg{i:02d}.mp4"
    d = seg_durs[i]
    run(["ffmpeg", "-y", "-v", "error",
         "-loop", "1", "-t", f"{d:.3f}", "-i", img,
         "-i", f"trimmed/{n}.mp3",
         "-filter_complex", f"[1:a]apad=whole_dur={d:.3f}[a]",
         "-map", "0:v", "-map", "[a]",
         "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", "30",
         "-c:a", "aac", "-b:a", "160k", "-t", f"{d:.3f}", seg])

# Silent insert: the path beat's query panel (frames/img_query.png)
# sits between the last load-beat sentence (seg07) and "One, the
# path." (seg08), so the viewer reads the query before its answer
# appears. No narration.
QUERY_SECONDS = 3.0
order = [f"seg{i:02d}.mp4" for i in range(len(files))]
if os.path.exists("frames/img_query.png"):
    run(["ffmpeg", "-y", "-v", "error",
         "-loop", "1", "-t", f"{QUERY_SECONDS:.3f}", "-i", "frames/img_query.png",
         "-f", "lavfi", "-i", "anullsrc=r=24000:cl=mono",
         "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", "30",
         "-c:a", "aac", "-b:a", "160k", "-t", f"{QUERY_SECONDS:.3f}",
         "segments/seg_query.mp4"])
    order.insert(8, "seg_query.mp4")
    print(f"inserted seg_query.mp4 ({QUERY_SECONDS:.1f}s, silent) after seg07")
    print(f"TOTAL with query panel: {total + QUERY_SECONDS:.2f}s")

with open("segments/list.txt", "w") as fh:
    for name in order:
        fh.write(f"file '{name}'\n")
run(["ffmpeg", "-y", "-v", "error", "-f", "concat", "-safe", "0",
     "-i", "segments/list.txt", "-c", "copy", "brakecheck-demo.mp4"])
print("wrote brakecheck-demo.mp4")
print("ffprobe:", subprocess.check_output(
    ["ffprobe", "-v", "error", "-show_entries", "format=duration,size",
     "-show_entries", "stream=width,height,codec_name",
     "-of", "default=nw=1", "brakecheck-demo.mp4"], text=True))
