#!/usr/bin/env python3
"""Synthesize per-sentence narration MP3s for BrakeCheck via Cartesia Sonic-3.

Reads `CARTESIA_API_KEY` from the environment (never stored in code) and
writes `video/audio/s00.mp3 .. sNN.mp3` matching `scratch/sentences.json`.
Uses Cartesia Sonic-3's native `generation_config.emotion` per sentence so
captions stay clean while narration has natural, curated delivery.

Usage (from `video/`):
  python3 scratch/synthesize_audio.py
  python3 scratch/synthesize_audio.py --voice <VOICE_ID> --only 0,7
"""
import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

VIDEO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(VIDEO_DIR)

# Default studio narrator voice: Clive - Measured Expert (composed, articulate en)
# Alternative lively voice:      a33f7a4c-100f-41cf-a1fd-5822e8fc253f (Lauren - Lively Narrator)
DEFAULT_VOICE_ID = "b24f41fd-00a3-4cd8-992a-a0c9f13f3ef1"
DEFAULT_MODEL = "sonic-3"
CARTESIA_VERSION = "2025-04-16"
TTS_URL = "https://api.cartesia.ai/tts/bytes"

# Subtle per-sentence Cartesia Sonic-3 emotion & speed cues matching each beat.
# Valid Sonic-3 emotions: neutral, calm, content, curious, confident, excited,
# skeptical, contemplative, determined.
SENTENCE_DELIVERY = {
    0: ("curious", 1.00),
    1: ("confident", 1.02),
    2: ("confident", 1.02),
    3: ("confident", 1.03),
    4: ("excited", 1.04),
    5: ("neutral", 1.03),
    6: ("confident", 1.02),
    7: ("curious", 1.02),
    8: ("skeptical", 1.01),
    9: ("confident", 1.02),
    10: ("confident", 1.02),
    11: ("skeptical", 1.00),
    12: ("confident", 1.02),
    13: ("excited", 1.03),
    14: ("calm", 0.98),
    15: ("confident", 1.02),
    16: ("excited", 1.04),
    17: ("calm", 0.99),
    18: ("contemplative", 0.99),
    19: ("confident", 1.02),
    20: ("skeptical", 1.00),
    21: ("confident", 1.02),
    22: ("confident", 1.02),
    23: ("excited", 1.03),
    24: ("determined", 1.02),
    25: ("confident", 1.02),
    26: ("calm", 0.96),
}

# Spoken-only pronunciation cleanup (never alters on-screen captions).
SPOKEN_REPLACEMENTS = [
    ("github.com/bionicles/brakecheck", "github dot com, slash bionicles, slash brakecheck"),
    ("no_conduit_path", "no conduit path"),
    ("brakecheck-cli", "BrakeCheck C L I"),
    ("IL4R", "I L 4 R"),
    ("JAK2", "JAK 2"),
    ("JAK1", "JAK 1"),
    ("STAT6", "STAT 6"),
    ("GATA3", "Gatta 3"),
    ("EP300", "E P 300"),
    ("ABAT", "A B A T"),
    ("stdio", "standard I O"),
    ("MCP", "M C P"),
    ("API", "A P I"),
]


def spoken_text(caption_text):
    out = caption_text
    for src, dst in SPOKEN_REPLACEMENTS:
        out = out.replace(src, dst)
    # Clean any stray multiple spaces
    return re.sub(r"\s+", " ", out).strip()


def synthesize_one(api_key, voice_id, model_id, text, emotion, speed):
    payload = {
        "model_id": model_id,
        "transcript": text,
        "voice": {"mode": "id", "id": voice_id},
        "output_format": {
            "container": "mp3",
            "sample_rate": 44100,
            "bit_rate": 192000,
        },
        "language": "en",
        "generation_config": {
            "emotion": emotion,
            "speed": speed,
            "volume": 1.0,
        },
    }
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        TTS_URL,
        data=data,
        method="POST",
        headers={
            "X-API-Key": api_key,
            "Cartesia-Version": CARTESIA_VERSION,
            "Content-Type": "application/json",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            return resp.read()
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Cartesia HTTP {e.code}: {body}") from e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--voice", default=DEFAULT_VOICE_ID, help="Cartesia voice UUID")
    ap.add_argument("--model", default=DEFAULT_MODEL, help="Cartesia model_id (default: sonic-3)")
    ap.add_argument("--out-dir", default="audio", help="Output directory (default: audio)")
    ap.add_argument("--only", default="", help="Comma-separated sentence indices to synthesize")
    ap.add_argument("--speed-scale", type=float, default=1.14, help="Global speed multiplier (default: 1.14, keeps total runtime cleanly under 3 minutes)")
    args = ap.parse_args()

    api_key = os.environ.get("CARTESIA_API_KEY", "").strip()
    if not api_key:
        sys.exit("CARTESIA_API_KEY is not set in the environment.")

    os.makedirs(args.out_dir, exist_ok=True)
    with open("scratch/sentences.json", encoding="utf-8") as fh:
        sentences = json.load(fh)

    selected = None
    if args.only.strip():
        selected = {int(x.strip()) for x in args.only.split(",") if x.strip()}

    for idx, (beat, text) in enumerate(sentences):
        if selected is not None and idx not in selected:
            continue
        emotion, base_speed = SENTENCE_DELIVERY.get(idx, ("neutral", 1.0))
        speed = round(max(0.6, min(1.5, base_speed * args.speed_scale)), 2)
        spoken = spoken_text(text)
        mp3_bytes = synthesize_one(api_key, args.voice, args.model, spoken, emotion, speed)
        out_path = os.path.join(args.out_dir, f"s{idx:02d}.mp3")
        with open(out_path, "wb") as fh:
            fh.write(mp3_bytes)
        print(f"s{idx:02d}.mp3 [{beat}] ({emotion}, speed={speed}): {len(mp3_bytes):,} bytes")
        time.sleep(0.15)


if __name__ == "__main__":
    main()
