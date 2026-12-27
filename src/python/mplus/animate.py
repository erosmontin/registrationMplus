"""Render a debug index to GIF: python -m mplus.animate DIRECTORY --output movie.gif."""
import argparse
import json
from pathlib import Path
import numpy as np


def animate(directory, output, fps=4, direction='forward'):
    # Optional rendering dependencies; registration itself never imports them.
    from PIL import Image, ImageDraw
    directory = Path(directory)
    index = json.loads((directory / 'index.json').read_text())
    frames = []
    for record in index['frames']:
        if record['direction'] != direction:
            continue
        if 'png' in record or 'bmp' in record:
            name = (record.get('annotated_png') or record.get('png')
                    or record.get('annotated_bmp') or record['bmp'])
            with Image.open(directory / name) as image:
                frames.append(image.convert('RGB'))
            continue
        import SimpleITK as sitk
        stem = record['stem']
        native = sitk.ReadImage(str(directory / (stem + '_warped.nii.gz')))
        volume = sitk.GetArrayFromImage(native)
        spacing = native.GetSpacing()[::-1]
        grid = sitk.GetArrayFromImage(sitk.ReadImage(str(directory / (stem + '_grid.nii.gz'))))
        labels_path = directory / (stem + '_labels.nii.gz')
        labels = sitk.GetArrayFromImage(sitk.ReadImage(str(labels_path))) if labels_path.exists() else None
        lo, hi = np.percentile(volume[np.isfinite(volume)], [1, 99])
        panels = []
        for axis in range(3):
            sl = [slice(None)] * 3
            sl[axis] = volume.shape[axis] // 2
            sl = tuple(sl)
            gray = (255 * np.clip((volume[sl] - lo) / max(hi - lo, 1e-12), 0, 1)).astype('uint8')
            rgb = np.repeat(gray[..., None], 3, axis=-1)
            rgb[grid[sl] != 0] = [40, 220, 80]
            if labels is not None:
                for label, color in ((1, [240, 80, 60]), (2, [80, 150, 250])):
                    selected = labels[sl] == label
                    rgb[selected] = (.6 * rgb[selected] + .4 * np.array(color)).astype('uint8')
            axes = [d for d in range(3) if d != axis]
            height, width = gray.shape[0] * spacing[axes[0]], gray.shape[1] * spacing[axes[1]]
            scale = 256 / max(height, width)
            tile = Image.fromarray(np.flipud(rgb)).resize((max(1, round(width * scale)), max(1, round(height * scale))))
            panel = Image.new('RGB', (256, 256))
            panel.paste(tile, ((256-tile.width)//2, (256-tile.height)//2))
            panels.append(panel)
        canvas = Image.new('RGB', (768, 282))
        for i, panel in enumerate(panels):
            canvas.paste(panel, (256 * i, 26))
        ImageDraw.Draw(canvas).text((4, 4), f"{record['stage']} level {record['level']} {record['event']} accepted {record['accepted_iteration']}", fill='white')
        frames.append(canvas)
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
