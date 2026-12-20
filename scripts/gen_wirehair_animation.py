#!/usr/bin/env python3
"""Generate an animated GIF for the top of catid/wirehair README.md.

Illustrates Wirehair's rateless fountain code in ~7.5s:
  1. K = 8 original data blocks stream across a lossy network.
  2. 3 blocks (#2, #5, #7) are dropped in transit (no retransmit request).
  3. 3 rateless repair blocks (R1, R2, R3) stream behind them.
  4. Once any 8 blocks arrive (5 original + 3 repair), Wirehair reconstructs
     the 3 missing blocks cleanly with zero round-trips.
"""

from __future__ import annotations

import math
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

# Canvas dimensions (rendered at 2x supersampling then downsampled via LANCZOS)
W, H = 860, 286
SCALE = 2
SW, SH = W * SCALE, H * SCALE

FPS = 20
DURATION_S = 7.6
TOTAL_FRAMES = int(round(FPS * DURATION_S))

# Brand-harmonized dark slate palette (crisp on both GitHub Light & Dark themes)
BG_OUTER = (15, 23, 42, 255)        # #0f172a
BG_CARD = (18, 26, 46, 255)         # #121a2e
BG_PANEL = (25, 36, 61, 255)        # #19243d
BORDER_CARD = (51, 65, 85, 255)     # #334155
BORDER_PANEL = (45, 59, 86, 255)    # #2d3b56
LANE_BG = (14, 21, 38, 255)         # #0e1526

TEXT_WHITE = (248, 250, 252, 255)   # #f8fafc
TEXT_MUTED = (148, 163, 184, 255)   # #94a3b8
TEXT_DIM = (100, 116, 139, 255)     # #64748b

BLUE_FILL = (14, 165, 233, 255)     # #0ea5e9
BLUE_LIGHT = (125, 211, 252, 255)   # #7dd3fc

AMBER_FILL = (245, 158, 11, 255)    # #f59e0b
AMBER_LIGHT = (253, 224, 71, 255)   # #fde047
AMBER_STRIPE = (251, 191, 36, 255)  # #fbbf24 (opaque warm stripe)

RED_FILL = (244, 63, 94, 255)       # #f43f5e
RED_LIGHT = (253, 164, 175, 255)    # #fda4af

GREEN_FILL = (34, 197, 94, 255)     # #22c55e
GREEN_LIGHT = (134, 239, 172, 255)  # #86efac

FONT_BOLD_PATH = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_REG_PATH = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
FONT_MONO_BOLD_PATH = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"


def load_font(path: str, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(path, size * SCALE)


def lerp(a: float, b: float, t: float) -> float:
    return a + (b - a) * t


def clamp01(x: float) -> float:
    return 0.0 if x < 0.0 else (1.0 if x > 1.0 else x)


def ease_out_cubic(t: float) -> float:
    t = clamp01(t)
    return 1.0 - (1.0 - t) ** 3


def ease_in_out_cubic(t: float) -> float:
    t = clamp01(t)
    return 4 * t * t * t if t < 0.5 else 1 - ((-2 * t + 2) ** 3) / 2


def ease_out_back(t: float) -> float:
    t = clamp01(t)
    c1 = 1.70158
    c3 = c1 + 1.0
    return 1.0 + c3 * ((t - 1.0) ** 3) + c1 * ((t - 1.0) ** 2)


def blend_rgba(
    c1: tuple[int, int, int, int],
    c2: tuple[int, int, int, int],
    t: float,
) -> tuple[int, int, int, int]:
    t = clamp01(t)
    return tuple(int(round(lerp(a, b, t))) for a, b in zip(c1, c2))  # type: ignore[return-value]


def with_alpha(c: tuple[int, int, int, int], a: float) -> tuple[int, int, int, int]:
    return (c[0], c[1], c[2], int(round(clamp01(a) * 255)))


def S(v: float) -> float:
    return v * SCALE


def draw_rrect(
    draw: ImageDraw.ImageDraw,
    x: float,
    y: float,
    w: float,
    h: float,
    r: float,
    fill=None,
    outline=None,
    width: float = 1.0,
):
    draw.rounded_rectangle(
        [S(x), S(y), S(x + w), S(y + h)],
        radius=S(r),
        fill=fill,
        outline=outline,
        width=max(1, int(round(S(width)))),
    )


def composite_rrect(
    canvas: Image.Image,
    x: float,
    y: float,
    w: float,
    h: float,
    r: float,
    fill=None,
    outline=None,
    width: float = 1.0,
):
    """Properly alpha-composite a translucent rounded rectangle onto canvas."""
    layer = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer, "RGBA")
    draw_rrect(d, x, y, w, h, r, fill=fill, outline=outline, width=width)
    canvas.alpha_composite(layer)


def draw_dashed_rrect(
    draw: ImageDraw.ImageDraw,
    x: float,
    y: float,
    w: float,
    h: float,
    color: tuple[int, int, int, int],
    dash: float = 5.0,
    gap: float = 4.0,
    width: float = 1.4,
):
    lw = max(1, int(round(S(width))))
    cx = x + 3
    while cx < x + w - 3:
        x2 = min(cx + dash, x + w - 3)
        draw.line([S(cx), S(y), S(x2), S(y)], fill=color, width=lw)
        draw.line([S(cx), S(y + h), S(x2), S(y + h)], fill=color, width=lw)
        cx += dash + gap
    cy = y + 3
    while cy < y + h - 3:
        y2 = min(cy + dash, y + h - 3)
        draw.line([S(x), S(cy), S(x), S(y2)], fill=color, width=lw)
        draw.line([S(x + w), S(cy), S(x + w), S(y2)], fill=color, width=lw)
        cy += dash + gap


def draw_centered_text(
    draw: ImageDraw.ImageDraw,
    cx: float,
    cy: float,
    text: str,
    font: ImageFont.FreeTypeFont,
    fill: tuple[int, int, int, int],
):
    bbox = draw.textbbox((0, 0), text, font=font)
    tw = bbox[2] - bbox[0]
    th = bbox[3] - bbox[1]
    tx = S(cx) - tw / 2.0 - bbox[0]
    ty = S(cy) - th / 2.0 - bbox[1]
    draw.text((tx, ty), text, font=font, fill=fill)


def draw_block(
    canvas: Image.Image,
    cx: float,
    cy: float,
    size: float,
    label: str,
    fill: tuple[int, int, int, int],
    border: tuple[int, int, int, int],
    text_color: tuple[int, int, int, int],
    font: ImageFont.FreeTypeFont,
    alpha: float = 1.0,
    scale: float = 1.0,
    glow: tuple[int, int, int, int] | None = None,
    is_repair: bool = False,
):
    if alpha <= 0.01 or scale <= 0.05:
        return
    layer = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
    d = ImageDraw.Draw(layer, "RGBA")
    sz = size * scale
    x = cx - sz / 2.0
    y = cy - sz / 2.0

    # Soft glow composited properly via separate layer
    if glow is not None:
        for pad, ga in [(6.0, 0.14), (3.0, 0.24)]:
            gl = Image.new("RGBA", canvas.size, (0, 0, 0, 0))
            gd = ImageDraw.Draw(gl, "RGBA")
            draw_rrect(
                gd, x - pad, y - pad, sz + 2 * pad, sz + 2 * pad,
                r=7.0 + pad * 0.4, fill=with_alpha(glow, ga * alpha),
            )
            canvas.alpha_composite(gl)

    draw_rrect(
        d, x, y, sz, sz, r=6.0 * scale,
        fill=with_alpha(fill, alpha),
        outline=with_alpha(border, alpha),
        width=1.4,
    )

    # Crisp accent bar at top of repair tiles (clean, never crosses text!)
    if is_repair and sz >= 20:
        bar_c = blend_rgba(fill, AMBER_LIGHT, 0.45)
        draw_rrect(
            d, x + 4 * scale, y + 2.5 * scale, sz - 8 * scale, 2.5 * scale,
            r=1.2 * scale, fill=with_alpha(bar_c, alpha),
        )

    draw_centered_text(d, cx, cy + (1.0 * scale if is_repair else 0.0), label, font, with_alpha(text_color, alpha))
    canvas.alpha_composite(layer)


# Geometry constants (generous 2-line header, zero text collisions)
SENDER_X, SENDER_Y, SENDER_W, SENDER_H = 22, 66, 186, 174
NET_X, NET_Y, NET_W, NET_H = 224, 66, 412, 174
RECV_X, RECV_Y, RECV_W, RECV_H = 652, 66, 186, 174

BLOCK_SZ = 33.0
GRID_DX = 40.0
GRID_DY = 40.0

LOST_IDS = {2, 5, 7}
REPAIR_MAP = [
    ("R1", 2),
    ("R2", 5),
    ("R3", 7),
]

# Packet launch schedule (seconds)
DATA_LAUNCH = [0.22 + i * 0.34 for i in range(8)]      # 0.22 .. 2.60
REPAIR_LAUNCH = [3.08, 3.44, 3.80]                     # streams cleanly right behind data
TRAVEL_TIME = 1.08
DROP_FRAC = 0.50

T_DROP_2 = DATA_LAUNCH[1] + TRAVEL_TIME * DROP_FRAC    # 1.10s
T_DROP_5 = DATA_LAUNCH[4] + TRAVEL_TIME * DROP_FRAC    # 2.12s
T_DROP_7 = DATA_LAUNCH[6] + TRAVEL_TIME * DROP_FRAC    # 2.80s
T_SOLVE_START = 4.98
T_SOLVE_END = 5.82
T_HOLD_END = 7.15
T_LOOP_END = DURATION_S


def grid_slot_center(panel_x: float, panel_y: float, idx1: int) -> tuple[float, float]:
    i = idx1 - 1
    col = i % 4
    row = i // 4
    grid_w = 3 * GRID_DX + BLOCK_SZ
    x0 = panel_x + (SENDER_W - grid_w) / 2.0 + BLOCK_SZ / 2.0
    y0 = panel_y + 44.0 + BLOCK_SZ / 2.0
    return (x0 + col * GRID_DX, y0 + row * GRID_DY)


def repair_dock_center(r_idx: int) -> tuple[float, float]:
    gap = 44.0
    cx0 = RECV_X + RECV_W / 2.0 - gap
    cy = RECV_Y + 145.0
    return (cx0 + r_idx * gap, cy)


def render_frame(frame_idx: int, fonts: dict[str, ImageFont.FreeTypeFont]) -> Image.Image:
    t = frame_idx / FPS

    loop_fade = 1.0
    if t > T_HOLD_END:
        loop_fade = 1.0 - clamp01((t - T_HOLD_END) / (T_LOOP_END - T_HOLD_END))
    elif t < 0.15:
        loop_fade = clamp01(t / 0.15)

    base = Image.new("RGBA", (SW, SH), BG_OUTER)
    draw = ImageDraw.Draw(base, "RGBA")

    # Outer rounded card
    draw_rrect(draw, 4, 4, W - 8, H - 8, r=14, fill=BG_CARD, outline=BORDER_CARD, width=1.2)

    # Clean 2-line header on left + legend on right (zero overlap!)
    draw.text((S(22), S(13)), "Wirehair Fountain Code", font=fonts["title"], fill=TEXT_WHITE)
    draw.text(
        (S(22), S(35)),
        "Any K blocks reconstruct the message — zero retransmits",
        font=fonts["sub"],
        fill=TEXT_MUTED,
    )

    legend_items = [
        (BLUE_FILL, "Data"),
        (AMBER_FILL, "Repair"),
        (RED_FILL, "Lost"),
        (GREEN_FILL, "Recovered"),
    ]
    lx = 580.0
    for color, lbl in legend_items:
        draw_rrect(draw, lx, 22, 10, 10, r=2.5, fill=color)
        draw.text((S(lx + 14), S(20)), lbl, font=fonts["legend"], fill=TEXT_MUTED)
        lx += 52.0 if lbl == "Data" else (62.0 if lbl == "Repair" else (50.0 if lbl == "Lost" else 76.0))

    # Three main zone panels
    draw_rrect(draw, SENDER_X, SENDER_Y, SENDER_W, SENDER_H, r=10, fill=BG_PANEL, outline=BORDER_PANEL, width=1.0)
    draw_rrect(draw, NET_X, NET_Y, NET_W, NET_H, r=10, fill=LANE_BG, outline=BORDER_PANEL, width=1.0)
    draw_rrect(draw, RECV_X, RECV_Y, RECV_W, RECV_H, r=10, fill=BG_PANEL, outline=BORDER_PANEL, width=1.0)

    draw_centered_text(draw, SENDER_X + SENDER_W / 2.0, SENDER_Y + 18, "SENDER (K = 8)", fonts["panel"], TEXT_MUTED)
    draw_centered_text(draw, NET_X + NET_W / 2.0, NET_Y + 18, "LOSSY NETWORK (NO ACKs)", fonts["panel"], TEXT_MUTED)
    draw_centered_text(draw, RECV_X + RECV_W / 2.0, RECV_Y + 18, "RECEIVER", fonts["panel"], TEXT_MUTED)

    # Network lane guides
    lane_y = NET_Y + 86.0
    loss_x = NET_X + NET_W / 2.0 - 46.0
    loss_w = 92.0

    draw.line([S(NET_X + 14), S(lane_y - 25), S(NET_X + NET_W - 14), S(lane_y - 25)], fill=(28, 39, 59, 255), width=max(1, int(S(1))))
    draw.line([S(NET_X + 14), S(lane_y + 25), S(NET_X + NET_W - 14), S(lane_y + 25)], fill=(28, 39, 59, 255), width=max(1, int(S(1))))

    # Animated subtle flow chevrons (pre-blended opaque color onto LANE_BG)
    for ci in range(7):
        frac = ((ci / 7.0) + (t * 0.22)) % 1.0
        ax = NET_X + 22 + frac * (NET_W - 44)
        ca = 0.45 * math.sin(frac * math.pi)
        chev_c = blend_rgba(LANE_BG, TEXT_DIM, ca)
        draw.line([S(ax - 4), S(lane_y - 5), S(ax + 1), S(lane_y)], fill=chev_c, width=max(1, int(S(1.4))))
        draw.line([S(ax - 4), S(lane_y + 5), S(ax + 1), S(lane_y)], fill=chev_c, width=max(1, int(S(1.4))))

    # Loss zone box (pre-blended subtle dark rose tint + pulsing border — NEVER neon solid pink!)
    loss_pulse = 0.0
    for idx1 in LOST_IDS:
        t_drop = DATA_LAUNCH[idx1 - 1] + TRAVEL_TIME * DROP_FRAC
        dt = abs(t - t_drop)
        if dt < 0.34:
            loss_pulse = max(loss_pulse, 1.0 - dt / 0.34)

    loss_fill = blend_rgba(LANE_BG, RED_FILL, 0.11 + 0.13 * loss_pulse)
    loss_bdr = blend_rgba(BORDER_PANEL, RED_FILL, 0.48 + 0.48 * loss_pulse)
    draw_rrect(draw, loss_x, NET_Y + 34, loss_w, 122, r=8, fill=loss_fill, outline=loss_bdr, width=1.3)
    draw_centered_text(
        draw,
        loss_x + loss_w / 2.0,
        NET_Y + 143,
        "Packet Loss",
        fonts["tiny"],
        blend_rgba(RED_LIGHT, TEXT_WHITE, 0.35 * loss_pulse),
    )

    # Sender: K = 8 grid
    for idx1 in range(1, 9):
        cx, cy = grid_slot_center(SENDER_X, SENDER_Y, idx1)
        launched = t >= DATA_LAUNCH[idx1 - 1]
        if launched:
            draw_block(
                base, cx, cy, BLOCK_SZ, str(idx1),
                fill=(29, 53, 87, 255), border=(56, 102, 150, 255),
                text_color=(148, 197, 232, 255), font=fonts["block"], alpha=0.92,
            )
        else:
            draw_block(
                base, cx, cy, BLOCK_SZ, str(idx1),
                fill=BLUE_FILL, border=BLUE_LIGHT,
                text_color=TEXT_WHITE, font=fonts["block"], alpha=1.0,
            )

    # Repair Fountain pill inside Sender bottom
    fountain_active = clamp01((t - 2.82) / 0.25) * (1.0 - clamp01((t - 4.35) / 0.30))
    draw = ImageDraw.Draw(base, "RGBA")
    draw_rrect(
        draw,
        SENDER_X + 16,
        SENDER_Y + 132,
        SENDER_W - 32,
        28,
        r=7,
        fill=blend_rgba((34, 47, 74, 255), (92, 58, 14, 255), fountain_active),
        outline=blend_rgba(BORDER_PANEL, AMBER_FILL, 0.35 + 0.65 * fountain_active),
        width=1.2,
    )
    draw_centered_text(
        draw,
        SENDER_X + SENDER_W / 2.0,
        SENDER_Y + 146,
        "+ Repair Fountain",
        fonts["small_bold"],
        blend_rgba(TEXT_MUTED, AMBER_LIGHT, 0.35 + 0.65 * fountain_active),
    )

    # Receiver: slots 1..8
    data_arrived = 0
    repairs_arrived = 0
    solve_p = clamp01((t - T_SOLVE_START) / (T_SOLVE_END - T_SOLVE_START))

    for idx1 in range(1, 9):
        cx, cy = grid_slot_center(RECV_X, RECV_Y, idx1)
        t_arr = DATA_LAUNCH[idx1 - 1] + TRAVEL_TIME
        if idx1 not in LOST_IDS and t >= t_arr:
            data_arrived += 1
            pop = ease_out_back(clamp01((t - t_arr) / 0.22))
            sc = 0.86 + 0.14 * pop
            draw_block(
                base, cx, cy, BLOCK_SZ, str(idx1),
                fill=BLUE_FILL, border=BLUE_LIGHT,
                text_color=TEXT_WHITE, font=fonts["block"], alpha=1.0, scale=sc,
            )
        elif idx1 in LOST_IDS and solve_p > 0.0:
            slot_order = {2: 0, 5: 1, 7: 2}[idx1]
            local_p = clamp01((solve_p - slot_order * 0.14) / 0.68)
            if local_p <= 0.01:
                d_slot = ImageDraw.Draw(base, "RGBA")
                draw_dashed_rrect(d_slot, cx - BLOCK_SZ / 2, cy - BLOCK_SZ / 2, BLOCK_SZ, BLOCK_SZ, blend_rgba(BG_PANEL, RED_FILL, 0.68))
                draw_centered_text(d_slot, cx, cy, str(idx1), fonts["block_dim"], blend_rgba(BG_PANEL, RED_LIGHT, 0.65))
            else:
                pop = ease_out_back(local_p)
                sc = 0.68 + 0.32 * pop
                c_fill = blend_rgba(AMBER_FILL, GREEN_FILL, ease_out_cubic(local_p))
                c_bdr = blend_rgba(AMBER_LIGHT, GREEN_LIGHT, ease_out_cubic(local_p))
                glow_c = GREEN_FILL if local_p > 0.55 else AMBER_FILL
                draw_block(
                    base, cx, cy, BLOCK_SZ, str(idx1),
                    fill=c_fill, border=c_bdr,
                    text_color=TEXT_WHITE, font=fonts["block"],
                    alpha=min(1.0, local_p * 1.4), scale=sc,
                    glow=glow_c if local_p < 0.96 else None,
                )
        else:
            t_drop = DATA_LAUNCH[idx1 - 1] + TRAVEL_TIME * DROP_FRAC
            dropped_known = (idx1 in LOST_IDS) and (t >= t_drop + 0.12)
            slot_c = blend_rgba(BG_PANEL, RED_FILL, 0.68) if dropped_known else (71, 85, 105, 255)
            num_c = blend_rgba(BG_PANEL, RED_LIGHT, 0.65) if dropped_known else (78, 94, 118, 255)
            d_slot = ImageDraw.Draw(base, "RGBA")
            draw_dashed_rrect(d_slot, cx - BLOCK_SZ / 2, cy - BLOCK_SZ / 2, BLOCK_SZ, BLOCK_SZ, slot_c)
            draw_centered_text(d_slot, cx, cy, str(idx1), fonts["block_dim"], num_c)

    # Receiver repair dock slots (R1, R2, R3) + solve arcs
    arc_layer = Image.new("RGBA", (SW, SH), (0, 0, 0, 0))
    ad = ImageDraw.Draw(arc_layer, "RGBA")

    for r_idx, (r_lbl, target_id) in enumerate(REPAIR_MAP):
        dx, dy = repair_dock_center(r_idx)
        t_arr = REPAIR_LAUNCH[r_idx] + TRAVEL_TIME
        if t >= t_arr:
            repairs_arrived += 1
            if solve_p <= 0.0:
                pop = ease_out_back(clamp01((t - t_arr) / 0.20))
                draw_block(
                    base, dx, dy, 28.0, r_lbl,
                    fill=AMBER_FILL, border=AMBER_LIGHT,
                    text_color=(24, 24, 27, 255), font=fonts["repair"],
                    alpha=1.0, scale=0.82 + 0.18 * pop, is_repair=True,
                )
            else:
                local_p = clamp01((solve_p - r_idx * 0.14) / 0.68)
                tx, ty = grid_slot_center(RECV_X, RECV_Y, target_id)
                mx = (dx + tx) / 2.0 + (18.0 if r_idx == 2 else (-16.0 if r_idx == 0 else 0.0))
                my = (dy + ty) / 2.0 - 10.0
                if 0.0 < local_p < 0.92:
                    pts = []
                    for si in range(13):
                        u = si / 12.0
                        bx = (1 - u) ** 2 * dx + 2 * (1 - u) * u * mx + u ** 2 * tx
                        by = (1 - u) ** 2 * dy + 2 * (1 - u) * u * my + u ** 2 * ty
                        pts.append((S(bx), S(by)))
                    arc_alpha = math.sin(local_p * math.pi)
                    ad.line(pts, fill=with_alpha(AMBER_LIGHT, 0.80 * arc_alpha), width=max(2, int(S(2.4))))
                    u = ease_in_out_cubic(local_p)
                    ox = (1 - u) ** 2 * dx + 2 * (1 - u) * u * mx + u ** 2 * tx
                    oy = (1 - u) ** 2 * dy + 2 * (1 - u) * u * my + u ** 2 * ty
                    ad.ellipse([S(ox - 5), S(oy - 5), S(ox + 5), S(oy + 5)], fill=with_alpha(GREEN_LIGHT, 0.96 * arc_alpha))

                fade_chip = max(0.38, 1.0 - 0.62 * local_p)
                draw_block(
                    base, dx, dy, 28.0, r_lbl,
                    fill=blend_rgba(AMBER_FILL, (32, 68, 54, 255), local_p),
                    border=blend_rgba(AMBER_LIGHT, GREEN_FILL, local_p),
                    text_color=blend_rgba((24, 24, 27, 255), GREEN_LIGHT, local_p),
                    font=fonts["repair"], alpha=fade_chip, is_repair=True,
                )
        else:
            d_dock = ImageDraw.Draw(base, "RGBA")
            draw_dashed_rrect(d_dock, dx - 14, dy - 14, 28, 28, (55, 68, 92, 255), dash=4, gap=3, width=1.1)
            draw_centered_text(d_dock, dx, dy, r_lbl, fonts["tiny"], (71, 85, 105, 255))

    base.alpha_composite(arc_layer)

    # In-flight packets across network lane
    start_x = SENDER_X + SENDER_W + 4.0
    end_x = RECV_X - 4.0

    for idx1 in range(1, 9):
        t0 = DATA_LAUNCH[idx1 - 1]
        u = (t - t0) / TRAVEL_TIME
        if u < 0.0 or u > 1.0:
            continue
        is_lost = idx1 in LOST_IDS
        if not is_lost:
            px = lerp(start_x, end_x, u)
            py = lane_y + (-7.0 if idx1 % 2 == 1 else 7.0) * math.sin(u * math.pi)
            for ti, ta in [(1, 0.18), (2, 0.08)]:
                tx = px - ti * 13.0
                if tx > NET_X + 10:
                    composite_rrect(base, tx - 13, py - 13, 26, 26, r=5, fill=with_alpha(BLUE_FILL, ta))
            draw_block(
                base, px, py, 30.0, str(idx1),
                fill=BLUE_FILL, border=BLUE_LIGHT,
                text_color=TEXT_WHITE, font=fonts["block"],
                alpha=1.0, glow=BLUE_FILL,
            )
        else:
            if u < DROP_FRAC:
                px = lerp(start_x, end_x, u)
                py = lane_y
                draw_block(
                    base, px, py, 30.0, str(idx1),
                    fill=BLUE_FILL, border=BLUE_LIGHT,
                    text_color=TEXT_WHITE, font=fonts["block"],
                    alpha=1.0, glow=BLUE_FILL,
                )
            else:
                du = clamp01((u - DROP_FRAC) / 0.42)
                if du < 1.0:
                    cx_drop = lerp(start_x, end_x, DROP_FRAC)
                    drop_x = cx_drop + du * 16.0
                    drop_y = lane_y + (du ** 1.5) * 40.0
                    a = 1.0 - ease_in_out_cubic(du)
                    # Expanding red shock ring on separate alpha layer
                    ring_layer = Image.new("RGBA", (SW, SH), (0, 0, 0, 0))
                    rd = ImageDraw.Draw(ring_layer, "RGBA")
                    rad = 15.0 + du * 22.0
                    rd.ellipse(
                        [S(cx_drop - rad), S(lane_y - rad), S(cx_drop + rad), S(lane_y + rad)],
                        outline=with_alpha(RED_FILL, 0.72 * (1.0 - du)),
                        width=max(1, int(S(1.8))),
                    )
                    base.alpha_composite(ring_layer)
                    draw_block(
                        base, drop_x, drop_y, 30.0, "×",
                        fill=RED_FILL, border=RED_LIGHT,
                        text_color=TEXT_WHITE, font=fonts["block"],
                        alpha=a, scale=1.0 - 0.24 * du,
                    )

    # In-flight repair blocks R1..R3
    for r_idx, (r_lbl, _) in enumerate(REPAIR_MAP):
        t0 = REPAIR_LAUNCH[r_idx]
        u = (t - t0) / TRAVEL_TIME
        if u < 0.0 or u > 1.0:
            continue
        px = lerp(start_x, end_x, u)
        py = lane_y + 8.0 * math.sin(u * math.pi)
        for ti, ta in [(1, 0.18), (2, 0.08)]:
            tx = px - ti * 13.0
            if tx > NET_X + 10:
                composite_rrect(base, tx - 13, py - 13, 26, 26, r=5, fill=with_alpha(AMBER_FILL, ta))
        draw_block(
            base, px, py, 30.0, r_lbl,
            fill=AMBER_FILL, border=AMBER_LIGHT,
            text_color=(24, 24, 27, 255), font=fonts["repair"],
            alpha=1.0, glow=AMBER_FILL, is_repair=True,
        )

    # Bottom status bar with exact chronological narration!
    draw = ImageDraw.Draw(base, "RGBA")
    total_recv = data_arrived + repairs_arrived
    dropped_so_far = [i for i, td in [(2, T_DROP_2), (5, T_DROP_5), (7, T_DROP_7)] if t >= td]

    if solve_p >= 0.95:
        status_text = "✓  All 8 / 8 blocks recovered from 5 original + 3 repair — 0 retransmits"
        pill_fill = (20, 83, 45, 255)
        pill_bdr = GREEN_FILL
        status_color = GREEN_LIGHT
        badge_text = "8 / 8  COMPLETE"
    elif solve_p > 0.0:
        status_text = "Wirehair solving: 5 original + 3 repair = 8 blocks  →  filling #2, #5, #7"
        pill_fill = (82, 54, 14, 255)
        pill_bdr = AMBER_FILL
        status_color = AMBER_LIGHT
        badge_text = "SOLVING (8 / 8)"
    elif t >= REPAIR_LAUNCH[0]:
        status_text = "No ACK needed — streaming rateless repair blocks (R1, R2, R3) to fill gaps"
        pill_fill = (55, 42, 18, 255)
        pill_bdr = AMBER_FILL
        status_color = AMBER_LIGHT
        badge_text = f"RECEIVED: {total_recv} / 8"
    elif dropped_so_far:
        lbls = ", ".join(f"#{d}" for d in dropped_so_far)
        noun = "Block" if len(dropped_so_far) == 1 else "Blocks"
        status_text = f"{noun} {lbls} dropped in transit — surviving blocks keep arriving cleanly"
        pill_fill = (68, 24, 38, 255)
        pill_bdr = RED_FILL
        status_color = RED_LIGHT
        badge_text = f"RECEIVED: {total_recv} / 8"
    else:
        status_text = "Streaming K = 8 original data blocks across a lossy network..."
        pill_fill = (20, 44, 72, 255)
        pill_bdr = BLUE_FILL
        status_color = BLUE_LIGHT
        badge_text = f"RECEIVED: {total_recv} / 8"

    bar_y = 250.0
    draw_rrect(draw, 22, bar_y, W - 44, 24, r=6, fill=(14, 21, 38, 255), outline=BORDER_PANEL, width=1.0)
    draw.text((S(34), S(bar_y + 5.5)), status_text, font=fonts["status"], fill=status_color)

    pill_w = 134.0
    pill_x = W - 22 - pill_w - 4
    draw_rrect(draw, pill_x, bar_y + 2.5, pill_w, 19, r=5, fill=pill_fill, outline=pill_bdr, width=1.0)
    draw_centered_text(draw, pill_x + pill_w / 2.0, bar_y + 12, badge_text, fonts["badge"], status_color)

    if loop_fade < 0.999:
        veil = Image.new("RGBA", (SW, SH), with_alpha(BG_CARD, (1.0 - loop_fade) * 0.45))
        base.alpha_composite(veil)

    return base.convert("RGB").resize((W, H), Image.Resampling.LANCZOS)


def main() -> int:
    out_gif = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/wave3_plan/wirehair_fountain_demo.gif")
    keyframes_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    out_gif.parent.mkdir(parents=True, exist_ok=True)
    if keyframes_dir is not None:
        keyframes_dir.mkdir(parents=True, exist_ok=True)

    fonts = {
        "title": load_font(FONT_BOLD_PATH, 16),
        "sub": load_font(FONT_REG_PATH, 11),
        "legend": load_font(FONT_REG_PATH, 10),
        "panel": load_font(FONT_BOLD_PATH, 11),
        "block": load_font(FONT_MONO_BOLD_PATH, 13),
        "block_dim": load_font(FONT_MONO_BOLD_PATH, 12),
        "repair": load_font(FONT_MONO_BOLD_PATH, 11),
        "small_bold": load_font(FONT_BOLD_PATH, 10),
        "tiny": load_font(FONT_REG_PATH, 10),
        "status": load_font(FONT_BOLD_PATH, 11),
        "badge": load_font(FONT_MONO_BOLD_PATH, 10),
    }

    keyframe_indices = {
        int(0.75 * FPS): "kf1_streaming.png",
        int(1.20 * FPS): "kf2_drop_impact.png",
        int(2.25 * FPS): "kf3_more_losses.png",
        int(3.90 * FPS): "kf4_repairs_flying.png",
        int(5.35 * FPS): "kf5_solving_arcs.png",
        int(6.40 * FPS): "kf6_recovered.png",
    }

    with tempfile.TemporaryDirectory(prefix="wh3_anim_") as tmp:
        tmp_path = Path(tmp)
        for fi in range(TOTAL_FRAMES):
            img = render_frame(fi, fonts)
            frame_file = tmp_path / f"frame_{fi:04d}.png"
            img.save(frame_file, optimize=False)
            if keyframes_dir is not None and fi in keyframe_indices:
                img.save(keyframes_dir / keyframe_indices[fi])

        palette = tmp_path / "palette.png"
        subprocess.run(
            [
                "ffmpeg", "-y", "-loglevel", "error",
                "-framerate", str(FPS),
                "-i", str(tmp_path / "frame_%04d.png"),
                "-vf", "palettegen=max_colors=128:stats_mode=diff",
                str(palette),
            ],
            check=True,
        )
        subprocess.run(
            [
                "ffmpeg", "-y", "-loglevel", "error",
                "-framerate", str(FPS),
                "-i", str(tmp_path / "frame_%04d.png"),
                "-i", str(palette),
                "-lavfi", "paletteuse=dither=none:diff_mode=rectangle",
                "-loop", "0",
                str(out_gif),
            ],
            check=True,
        )

    size_kb = out_gif.stat().st_size / 1024.0
    print(f"Wrote {out_gif} ({TOTAL_FRAMES} frames @ {FPS} fps, {DURATION_S:.1f}s, {size_kb:.1f} KiB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
