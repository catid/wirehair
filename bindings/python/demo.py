#!/usr/bin/env python3
"""End-to-end Wirehair V3 Python demo (1T and strip-parallel MT recovery)."""

from __future__ import annotations

from pathlib import Path
import sys

# P1-R2-09: If invoked directly as `python3 bindings/python/demo.py` after `pip install`,
# Python places `bindings/python/` at `sys.path[0]`. Strip it when no in-tree native shared
# library exists there so `import wirehair_v3` loads the installed wheel rather than the raw source tree.
_DEMO_DIR = Path(__file__).resolve().parent
_IN_TREE_PKG = _DEMO_DIR / "wirehair_v3"
if _IN_TREE_PKG.is_dir() and not any(_IN_TREE_PKG.glob("*wh3_py_native*")) and not any(_IN_TREE_PKG.glob("*wirehair*")):
    sys.path[:] = [
        p for p in sys.path if Path(p or ".").resolve() != _DEMO_DIR
    ]

import wirehair_v3 as wh3


def run_demo(k: int, block_bytes: int, workers: int) -> None:
    msg_bytes = k * block_bytes - 17
    msg = bytes(((i * 131) ^ (i >> 7)) & 0xFF for i in range(msg_bytes))

    desc = wh3.Descriptor(msg_bytes, block_bytes, seed=1)
    wire_desc = desc.serialize()
    rx_desc = wh3.Descriptor.validate(wire_desc)

    with (
        wh3.Encoder(desc, msg, workers=workers) as enc,
        wh3.Decoder(rx_desc, workers=workers, use_external_output=True) as dec,
    ):
        pkt = bytearray(block_bytes)
        pkt_mv = memoryview(pkt)
        sent = 0
        dropped = 0
        repairs = 0
        decoded = False

        # Drop every 5th systematic packet (20% loss) and recover with repair packets.
        for pid in range(k):
            if pid % 5 == 0:
                dropped += 1
                continue
            n = enc.emit_packet_into(pid, pkt)
            sent += 1
            if dec.push_packet(pid, pkt_mv[:n]):
                decoded = True
                break

        rid = k
        while not decoded:
            n = enc.emit_repair_into(rid, pkt)
            sent += 1
            repairs += 1
            if dec.push_packet(rid, pkt_mv[:n]):
                decoded = True
            rid += 1

        recovered = dec.external_output_bytes()
        assert recovered == msg, "recovered payload mismatch"

    print(
        f"[Py   {workers}T] K={k:<6} S={block_bytes:<4}B  dropped={dropped:<4} "
        f"repairs={repairs:<4} overhead={sent - k:+d}  OK ({len(recovered)} B verified)"
    )


def main() -> None:
    print(f"Wirehair V3 Python demo (active ISA: {wh3.active_isa_name()})")
    run_demo(1024, 1408, 1)
    run_demo(4096, 1408, 4)


if __name__ == "__main__":
    main()
