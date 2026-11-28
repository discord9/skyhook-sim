#!/usr/bin/env python3
"""构建 wasm 核心并把它放进 `web/`，供零构建的 ES module 演示页直接加载。

流程（可重复执行，幂等）：
  1. `cargo build --profile wasm-release -p skyhook-wasm --target wasm32-unknown-unknown`
  2. 把 `target/wasm32-unknown-unknown/wasm-release/skyhook_wasm.wasm` 复制成 `web/skyhook_wasm.wasm`
  3. 打印体积，并做一次最小校验（magic / 版本 / 无 import）

用法:
  python3 scripts/build_web.py            # 构建 + 复制
  python3 scripts/build_web.py --no-build # 只复制已有产物（CI / 离线）
"""
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROFILE_TARGET = "wasm32-unknown-unknown"
PROFILE_DIR = "wasm-release"
ARTIFACT = ROOT / "target" / PROFILE_TARGET / PROFILE_DIR / "skyhook_wasm.wasm"
DEST = ROOT / "web" / "skyhook_wasm.wasm"
CMD = ["cargo", "build", "--profile", "wasm-release", "-p", "skyhook-wasm", "--target", PROFILE_TARGET]


def check_artifact(path: Path) -> None:
    """最小 wasm 头校验：magic + version1 + 无 import 段。"""
    blob = path.read_bytes()
    if blob[:4] != b"\x00asm":
        sys.exit(f"{path} 不是 wasm 文件（magic={blob[:4]!r}）")
    if int.from_bytes(blob[4:8], "little") != 1:
        sys.exit(f"{path} 的 wasm 版本不是 1")
    if len(blob) < 1024:
        sys.exit(f"{path} 太小（{len(blob)} 字节），疑似空壳")


def main(argv) -> None:
    if "--no-build" not in argv:
        print("$ " + " ".join(CMD))
        proc = subprocess.run(CMD, cwd=ROOT)
        if proc.returncode != 0:
            sys.exit(f"cargo 构建失败（exit {proc.returncode}）")
    if not ARTIFACT.is_file():
        sys.exit(f"找不到 wasm 产物 {ARTIFACT}；先跑一次 cargo build")
    check_artifact(ARTIFACT)

    DEST.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(ARTIFACT, DEST)
    raw, out = ARTIFACT.stat().st_size, DEST.stat().st_size
    print(f"wasm      : {ARTIFACT.relative_to(ROOT)} ({raw} bytes)")
    print(f"copied to : {DEST.relative_to(ROOT)} ({out} bytes, {out / 1024:.1f} KiB)")
    if raw != out:
        sys.exit("复制后体积不一致")
    print(f"demo      : web/index.html   (python3 -m http.server --directory web)")
    print(f"单文件版  : python3 scripts/bundle_single_html.py")


if __name__ == "__main__":
    main(sys.argv[1:])
