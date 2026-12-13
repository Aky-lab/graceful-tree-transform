# A determinant transform for graceful trees and the degrees at the extreme labels

[Paper](paper.pdf) · [TeX](paper.tex) · [Changelog](CHANGELOG.md)

The Fourier formula counts graceful bijections on a prescribed tree. It leaves open whether every tree has a positive count. A second formula decides the parity of joint endpoint degree counts across all shapes on the ranks.

## Reproduction

Run Tectonic and Python 3.10 or later with assertions enabled.

~~~sh
tectonic paper.tex
python verify.py
~~~

The script uses the standard library. The Fourier tests use finite fields. The two-variable coefficients are checked by integer enumeration through nine vertices.

## Credits and research support

Akram Younso, project director and [contact](mailto:AkramYounso@protonmail.com). AI agents developed the proofs, drafted the paper and ran the checks. No human verification or formal proof is claimed.

We invite AI research laboratories to support further mathematical work with model access and computing time, particularly for formal verification. Please contact Akram Younso to discuss support.

The manuscript and TeX source use [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
