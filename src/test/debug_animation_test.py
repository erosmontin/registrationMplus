#!/usr/bin/env python3
"""Check GIF playback of PNG render manifests."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('debug_animate', ROOT / 'src/python/mplus/animate.py')
animation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(animation)


class AnimationFormats(unittest.TestCase):
    def test_png_with_annotations(self):
        (ROOT/'workspace/cache').mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=ROOT/'workspace/cache') as directory:
            root = Path(directory)
            for name, color in [('first.png', 'red'), ('first_annotated.png', 'green'),
                                ('new.png', 'black'), ('new_annotated.png', 'blue')]:
                Image.new('RGB', (8, 8), color).save(root / name)
            (root / 'index.json').write_text(json.dumps({'frames': [
                {'direction': 'forward', 'png': 'first.png', 'annotated_png': 'first_annotated.png'},
                {'direction': 'forward', 'png': 'new.png', 'annotated_png': 'new_annotated.png'},
            ]}))
            self.assertEqual(animation.animate(root, root/'out.gif'), 2)
            with Image.open(root/'out.gif') as movie:
                self.assertEqual(movie.n_frames, 2)
                self.assertEqual(movie.convert('RGB').getpixel((0, 0)), (0, 128, 0))
                movie.seek(1)
                self.assertEqual(movie.convert('RGB').getpixel((0, 0)), (0, 0, 255))


if __name__ == '__main__':
    unittest.main()
