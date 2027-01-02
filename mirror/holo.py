#!/usr/bin/env python3
"""Turn a picture into a pattern of dots that a laser pointer turns back into the picture.
   python3 holo.py picture.png --pitch 20 --cells 512 --far 3 --beam 3
Needs numpy and pillow. Writes dots.png (black = mark a dot, one pixel per grid step) and wall.png (what the wall should show).
The picture should be light on a black background. wall.png assumes the laser is focused to its smallest spot ON THE WALL. By Perry, perry-builds.github.io. Do what you like with it."""
import argparse
import numpy as np
from PIL import Image
a = argparse.ArgumentParser()
a.add_argument('picture')
a.add_argument('--pitch', type=float, default=20, help='distance between dots, in thousandths of a mm')
a.add_argument('--cells', type=int, default=512, help='grid steps along each side (an even number)')
a.add_argument('--far', type=float, default=3, help='distance to the wall, in meters')
a.add_argument('--beam', type=float, default=3, help='width of the laser beam, in mm')
a.add_argument('--color', type=float, default=650, help='laser wavelength in nm: red 650, green 532')
o = a.parse_args()
N = o.cells // 2 * 2
fft = lambda m: np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(m)))
back = lambda m: np.fft.fftshift(np.fft.ifft2(np.fft.ifftshift(m)))

# 1. The wall. Our picture goes in the upper half, clear of the bright spot in the middle. Its twin will land in the lower half.
s = N * 3 // 8
im = Image.open(o.picture).convert('L'); im.thumbnail((s, s))
want = np.zeros((N, N)); w, h = im.size; top = N // 2 - N // 24 - h; left = (N - w) // 2
want[top:top + h, left:left + w] = np.asarray(im, float) / 255
light = np.sqrt(want); lit = want > .02; upper = np.arange(N)[:, None] < N // 2

# 2. Go back and forth between wall and glass, each time keeping what we can and fixing what we must.
rng = np.random.default_rng(1); wall = light * np.exp(2j * np.pi * rng.random((N, N)))
for i in range(60):
    glass = back(wall).real; glass /= glass.std(); q = min(1, i / 40)
    glass = (1 - q) * glass + q * np.sign(glass - np.median(glass))   # slowly insist on "dot or no dot"
    seen = fft(glass); k = (np.abs(seen)[lit] * light[lit]).sum() / (light[lit] ** 2).sum()
    wall = np.where(upper, k * light * np.exp(1j * np.angle(seen)), 0)
glass = back(wall).real; dots = glass > np.median(glass)
dpi = 25400 / o.pitch
Image.fromarray(np.where(dots, 0, 255).astype('uint8')).convert('1').save('dots.png', dpi=(dpi, dpi))

# 3. Check it: shine a round beam through the dots and look at the wall.
r = (np.arange(N) - N / 2) * o.pitch / 1000; g = np.exp(-(r / (o.beam / 2)) ** 2)
shine = np.abs(fft((1. - dots) * g[:, None] * g[None])) ** 2
view = np.clip(shine / np.percentile(shine[lit], 97), 0, 1); Image.fromarray((view * 255).astype('uint8')).save('wall.png')
back_of = np.zeros_like(lit); back_of[N // 16:N // 2 - N // 16, N // 8:-N // 8] = True; back_of &= want < .005
field = o.color * 1e-6 * o.far * 1000 / (o.pitch / 1000)
print(f'{int(dots.sum())} dots, patch {N * o.pitch / 1000:.1f} mm square, file is {dpi:.0f} dots per inch')
print(f'picture at {o.far:g} m: {field * w / N:.0f} x {field * h / N:.0f} mm; the beam covers about {o.beam * 1000 / o.pitch:.0f} dots across')
print(f'picture is {shine[want > .5].mean() / shine[back_of].mean():.0f} times brighter than the dark around it, if every dot is perfect')
