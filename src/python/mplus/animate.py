"""Render a debug index to GIF: python -m mplus.animate DIRECTORY --output movie.gif."""
import argparse
import json
from pathlib import Path


def animate(directory, output, fps=4, direction='forward'):
    # Optional rendering dependencies; registration itself never imports them.
    from PIL import Image
    directory = Path(directory)
    index = json.loads((directory / 'index.json').read_text())
    frames = []
    for record in index['frames']:
        if record['direction'] != direction:
            continue
        if 'png' not in record:
            raise ValueError('PNG frame missing; render the saved history with mplus-debug first')
        name = record.get('annotated_png') or record['png']
        with Image.open(directory / name) as image:
            frames.append(image.convert('RGB'))
    if not frames:
        raise ValueError('no frames for requested direction')
    frames[0].save(output, save_all=True, append_images=frames[1:], duration=round(1000 / fps), loop=0)
    return len(frames)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory')
    p.add_argument('--output', required=True)
    p.add_argument('--fps', type=float, default=4)
    p.add_argument('--direction', choices=['forward', 'backward'], default='forward')
    a = p.parse_args()
    if a.fps <= 0:
        p.error('--fps must be positive')
    print(f'{animate(a.directory, a.output, a.fps, a.direction)} frames written')


if __name__ == '__main__':
    main()
