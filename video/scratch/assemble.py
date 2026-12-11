#!/usr/bin/env python3
"""Assemble the BrakeCheck demo mp4 from per-sentence frames (+ TTS audio or --silent).

Modes:
  python3 scratch/assemble.py           Use TTS chunks in audio/s00.mp3..sNN.mp3
  python3 scratch/assemble.py --silent  Build a timed silent preview mp4 without TTS files

Output: video/brakecheck-demo.mp4 (1920x1080, libx264 + aac).
"""
import argparse
import glob
import json
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print("FAILED:", " ".join(cmd))
        print(r.stderr[-2000:])
        sys.exit(1)
    return r


def dur(f):
    out = subprocess.check_output(
        ["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", f],
        text=True,
    )
    return float(out.strip())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--silent",
        action="store_true",
        help="Assemble a timed preview video with silent audio (no audio/s*.mp3 required).",
    )
    args = ap.parse_args()

    os.makedirs("trimmed", exist_ok=True)
    os.makedirs("segments", exist_ok=True)

    with open("scratch/sentences.json", encoding="utf-8") as fh:
        sentences = json.load(fh)
    n_sent = len(sentences)

    # Locate the first b7 sentence so we insert the silent 4-layer Cypher card right before it.
    query_insert_idx = next(
        (i for i, (beat, _) in enumerate(sentences) if beat == "b7"),
        None,
    )

    if args.silent:
        seg_durs = []
        for i, (_, text) in enumerate(sentences):
            words = max(1, len(text.split()))
            # Natural crisp narration pacing (~200 wpm), minimum 2.2s per caption card.
            d = max(2.2, words / 3.4 + 0.30)
            if i == n_sent - 1:
                d += 0.80
            seg_durs.append(d)
            img = f"frames/img_s{i:02d}.png"
            seg = f"segments/seg{i:02d}.mp4"
            run(
                [
                    "ffmpeg", "-y", "-v", "error",
                    "-loop", "1", "-t", f"{d:.3f}", "-i", img,
                    "-f", "lavfi", "-i", "anullsrc=r=44100:cl=mono",
                    "-c:v", "libx264", "-preset", "veryfast", "-pix_fmt", "yuv420p", "-r", "30",
                    "-c:a", "aac", "-ar", "44100", "-ac", "1", "-b:a", "160k", "-t", f"{d:.3f}", seg,
                ]
            )
            print(f"s{i:02d} (silent preview): {d:.2f}s")
        total = sum(seg_durs)
    else:
        files = sorted(glob.glob("audio/s*.mp3"))
        if len(files) != n_sent:
            sys.exit(
                f"expected {n_sent} audio chunks in video/audio/s00.mp3..s{n_sent - 1:02d}.mp3, "
                f"got {len(files)}. Pass --silent for a timed preview without TTS audio."
            )
        seg_durs = []
        for i, f in enumerate(files):
            n = os.path.basename(f)
            t = f"trimmed/{n}"
            run(
                [
                    "ffmpeg", "-y", "-v", "error", "-i", f, "-af",
                    "silenceremove=start_periods=1:start_threshold=-40dB,"
                    "areverse,silenceremove=start_periods=1:start_threshold=-40dB,areverse",
                    "-c:a", "libmp3lame", "-b:a", "160k", t,
                ]
            )
            d = dur(t)
            gap = 0.60 if i == n_sent - 1 else 0.18
            seg_durs.append(d + gap)
            print(f"{n}: speech {d:.2f}s -> segment {d + gap:.2f}s")

        total = sum(seg_durs)
        for i, f in enumerate(files):
            n = os.path.basename(f).replace(".mp3", "")
            img = f"frames/img_{n}.png"
            seg = f"segments/seg{i:02d}.mp4"
            d = seg_durs[i]
            run(
                [
                    "ffmpeg", "-y", "-v", "error",
                    "-loop", "1", "-t", f"{d:.3f}", "-i", img,
                    "-i", f"trimmed/{n}.mp3",
                    "-filter_complex", f"[1:a]apad=whole_dur={d:.3f}[a]",
                    "-map", "0:v", "-map", "[a]",
                    "-c:v", "libx264", "-preset", "veryfast", "-pix_fmt", "yuv420p", "-r", "30",
                    "-c:a", "aac", "-ar", "44100", "-ac", "1", "-b:a", "160k", "-t", f"{d:.3f}", seg,
                ]
            )

    order = [f"seg{i:02d}.mp4" for i in range(n_sent)]
    query_seconds = 2.5
    if query_insert_idx is not None and os.path.exists("frames/img_query.png"):
        run(
            [
                "ffmpeg", "-y", "-v", "error",
                "-loop", "1", "-t", f"{query_seconds:.3f}", "-i", "frames/img_query.png",
                "-f", "lavfi", "-i", "anullsrc=r=44100:cl=mono",
                "-c:v", "libx264", "-preset", "veryfast", "-pix_fmt", "yuv420p", "-r", "30",
                "-c:a", "aac", "-ar", "44100", "-ac", "1", "-b:a", "160k", "-t", f"{query_seconds:.3f}",
                "segments/seg_query.mp4",
            ]
        )
        order.insert(query_insert_idx, "seg_query.mp4")
        total += query_seconds
        print(f"inserted seg_query.mp4 ({query_seconds:.1f}s) before seg{query_insert_idx:02d}")

    print(f"TOTAL video duration: {total:.2f}s")

    with open("segments/list.txt", "w", encoding="utf-8") as fh:
        for name in order:
            fh.write(f"file '{name}'\n")
    run(
        [
            "ffmpeg", "-y", "-v", "error", "-f", "concat", "-safe", "0",
            "-i", "segments/list.txt", "-c", "copy", "-movflags", "+faststart", "brakecheck-demo.mp4",
        ]
    )
    print("wrote video/brakecheck-demo.mp4")
    print(
        "ffprobe:",
        subprocess.check_output(
            [
                "ffprobe", "-v", "error",
                "-show_entries", "format=duration,size",
                "-show_entries", "stream=width,height,codec_name",
                "-of", "default=nw=1", "brakecheck-demo.mp4",
            ],
            text=True,
        ),
    )


if __name__ == "__main__":
    main()
