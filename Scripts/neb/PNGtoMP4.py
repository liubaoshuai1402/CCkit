#!/usr/bin/env python3
# CCkit 功能说明：将当前目录中按数字排序的 PNG 图片转换为 MP4 视频。
"""Encode a directory of PNG frames with equal display times."""

import argparse
import math
import re
from pathlib import Path
from tempfile import TemporaryDirectory

import imageio.v2 as imageio


MIN_VIDEO_FPS = 30


def sort_key(path: Path) -> tuple[int, str]:
    """Sort using the first number in the filename and break ties by name."""
    match = re.search(r"\d+", path.name)
    return (int(match.group()) if match else 0, path.name)


def png2mp4(output: str | Path = "animation.mp4", fps: float = 10) -> None:
    """Show each input image for 1/fps seconds, encoding at 30 FPS or higher."""
    if not math.isfinite(fps) or fps <= 0 or not math.isfinite(MIN_VIDEO_FPS / fps):
        raise ValueError("--fps must be a finite, positive image rate.")

    frames = sorted((path for path in Path.cwd().glob("*.png") if path.is_file()), key=sort_key)
    if not frames:
        print("No PNG files found.")
        return

    # Use an integer multiple of the input image rate so each image takes
    # exactly the same time, including the last image.
    copies_per_image = max(1, math.ceil(MIN_VIDEO_FPS / fps))
    video_fps = fps * copies_per_image
    destination = Path(output).expanduser()
    with TemporaryDirectory(prefix=".png-to-mp4-", dir=destination.parent) as temp_dir:
        staged = Path(temp_dir) / destination.name
        with imageio.get_writer(staged, fps=video_fps) as writer:
            for path in frames:
                print(f"Processing: {path.name}")
                frame = imageio.imread(path)
                for _ in range(copies_per_image):
                    writer.append_data(frame)
        staged.replace(destination)

    print(f"Saved: {destination} ({len(frames)} images, {len(frames) / fps:.6g} s at {video_fps:.6g} video fps)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Convert PNG images in the current directory to MP4.")
    parser.add_argument("-o", "--output", type=Path, default=Path("animation.mp4"), help="MP4 output path")
    parser.add_argument(
        "-f", "--fps", type=float, default=1.5,
        help="input images shown per second (default: 1.5); encoded video runs at 30 FPS or higher",
    )
    args = parser.parse_args()
    try:
        png2mp4(args.output, args.fps)
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
