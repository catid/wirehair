"""Composite a 2x antialiased Wirehair HUD onto raw RGB PNG frames.

python3 composite_wirehair_hud.py \
    --input-dir /tmp/wh3_blender/frames_raw \
    --output-dir /tmp/wh3_blender/frames
"""

import argparse
from functools import lru_cache
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

from render_wirehair_blender import (
    FONTS,
    FPS,
    HEIGHT,
    TOTAL_FRAMES,
    WIDTH,
    ZONES,
    get_hud_state,
    parse_frames,
)


SS = 2
MIN_STATUS_GAP = 100
EDGE = "#263552"
MUTED = "#94a3b8"

LEGEND = (
    ("Data", "#0ea5e9"),
    ("Repair", "#f59e0b"),
    ("Lost", "#f43f5e"),
    ("Recovered", "#22c55e"),
)


@lru_cache(None)
def font(style, size):
    filename = {
        "bold": "DejaVuSans-Bold",
        "sans": "DejaVuSans",
        "mono": "DejaVuSansMono-Bold",
    }[style]

    return ImageFont.truetype(
        str(FONTS/(filename+".ttf")),
        round(size*SS),
    )


def bounds(
    body, face, x, y,
    centered=False, middle=False,
):
    """Return the draw origin and actual supersampled ink bounds."""
    a, b, c, d = face.getbbox(body)

    w, h = c-a, d-b

    left = round(x*SS - (w/2 if centered else 0))
    top = round(y*SS - (h/2 if middle else 0))

    return (
        (left-a, top-b),
        (left, top, left+w, top+h),
    )


def status_layout(state):
    narrative = bounds(
        state["narrative"],
        font("bold", 10.5),
        24, 255,
        middle=True,
    )

    face = font("mono", 10)

    pill_width = max(
        126,
        22+round(face.getlength(state["pill"])/SS),
    )

    left = 818-pill_width

    pill = bounds(
        state["pill"],
        face,
        left+pill_width/2,
        255,
        True,
        True,
    )

    x0, y0, x1, y1 = narrative[1]
    gap = left-x1/SS

    a, b, c, d = pill[1]

    if (
        gap <= MIN_STATUS_GAP
        or x0 < 24*SS
        or y0 < 247*SS
        or y1 > 263*SS
        or a < (left+6)*SS
        or c > 812*SS
        or b < 247*SS
        or d > 263*SS
    ):
        raise ValueError(f"Status overflow: {state!r}")

    return narrative[0], pill[0], left, gap


@lru_cache(16)
def overlay(narrative, pill, color, width, height):
    """Cache the small number of distinct, completely static HUDs."""
    if (width, height) != (WIDTH, HEIGHT):
        raise ValueError("Expected 840x276 Cycles frames")

    layer = Image.new("RGBA", (width*SS, height*SS))
    draw = ImageDraw.Draw(layer)

    def rect(
        x0, y0, x1, y1,
        radius,
        fill=None,
        outline=None,
    ):
        draw.rounded_rectangle(
            (
                x0*SS,
                y0*SS,
                x1*SS-1,
                y1*SS-1,
            ),
            radius*SS,
            fill=fill,
            outline=outline,
            width=SS,
        )

    def text(
        body, x, y, style, size,
        fill, center=False,
    ):
        face = font(style, size)

        pos, _ = bounds(
            body, face, x, y,
            centered=center,
        )

        draw.text(pos, body, font=face, fill=fill)

    # Outer border.
    rect(0, 0, WIDTH, HEIGHT, 10, outline=EDGE)

    # Header.
    text(
        "Wirehair Fountain Code",
        16, 7,
        "bold", 15.5,
        "#f8fafc",
    )

    text(
        "K or more blocks for recovery — zero retransmits",
        16, 26,
        "sans", 10,
        MUTED,
    )

    # Right-aligned legend.
    right = WIDTH-16

    for name, swatch in reversed(LEGEND):
        x = right-round(
            font("sans", 10).getlength(name)/SS
        )

        text(
            name, x, 13,
            "sans", 10,
            "#cbd5e1",
        )

        rect(
            x-14, 13,
            x-5, 22,
            2, swatch,
        )

        right = x-32

    # Zone centers come directly from the camera projection.
    captions = (
        "SENDER (K = 8)",
        "LOSSY NETWORK (NO ACKs)",
        "RECEIVER",
    )

    for x, caption in zip(ZONES, captions):
        text(
            caption, x, 45,
            "bold", 9.5,
            MUTED, True,
        )

    # Status bar.
    npos, ppos, left, _ = status_layout(
        dict(narrative=narrative, pill=pill)
    )

    rect(
        14, 242,
        826, 268,
        6, "#141e33", EDGE,
    )

    draw.text(
        npos,
        narrative,
        font=font("bold", 10.5),
        fill=color,
    )

    fill = {
        "#34d399": "#0c302d",
        "#fb7185": "#321d31",
        "#fbbf24": "#30261f",
        "#38bdf8": "#102b43",
    }[color]

    rect(
        left, 246,
        818, 264,
        9, fill, color,
    )

    draw.text(
        ppos,
        pill,
        font=font("mono", 10),
        fill=color,
    )

    return layer.resize(
        (width, height),
        Image.Resampling.LANCZOS,
    )


def composite(raw, frame):
    state = get_hud_state(frame)

    layer = overlay(
        state["narrative"],
        state["pill"],
        state["color"],
        *raw.size,
    )

    return Image.alpha_composite(
        raw.convert("RGBA"), layer
    ).convert("RGB")


def main():
    parser = argparse.ArgumentParser(
        description=(
            f"Composite {TOTAL_FRAMES} "
            f"frames at {FPS} fps"
        )
    )

    parser.add_argument(
        "--input-dir", type=Path, required=True
    )

    parser.add_argument(
        "--output-dir", type=Path, required=True
    )

    parser.add_argument(
        "--frames", type=parse_frames
    )

    args = parser.parse_args()
    frames = args.frames

    if frames is None:
        frames = sorted(
            int(p.stem[6:])
            for p in args.input_dir.glob(
                "frame_[0-9][0-9][0-9][0-9].png"
            )
        )

    if not frames or any(
        f >= TOTAL_FRAMES for f in frames
    ):
        parser.error(
            "Expected frame_NNNN.png inputs "
            "in the range 0..269"
        )

    if (
        args.input_dir.resolve()
        == args.output_dir.resolve()
    ):
        parser.error(
            "Use distinct input and output directories "
            "to protect raw frames"
        )

    args.output_dir.mkdir(
        parents=True, exist_ok=True
    )

    for f in frames:
        name = f"frame_{f:04d}.png"

        with Image.open(args.input_dir/name) as raw:
            result = composite(raw, f)

        result.save(
            args.output_dir/name,
            compress_level=3,
        )

    print(
        f"Composited {len(frames)} frame(s) "
        f"in {args.output_dir}"
    )


if __name__ == "__main__":
    main()
