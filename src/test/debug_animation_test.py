#!/usr/bin/env python3
"""Check GIF playback of current PNG and older BMP render manifests."""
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
    def test_png_and_legacy_bmp_with_annotations(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name, color in [('old.bmp', 'red'), ('old_annotated.bmp', 'green'),
                                ('new.png', 'black'), ('new_annotated.png', 'blue')]:
                Image.new('RGB', (8, 8), color).save(root / name)
            (root / 'index.json').write_text(json.dumps({'frames': [
                {'direction': 'forward', 'bmp': 'old.bmp', 'annotated_bmp': 'old_annotated.bmp'},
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
