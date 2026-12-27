# License

## Source code (MIT License)

The source code under `MATLAB_Code/` and `python/`, except the third-party files listed in the next section, is released under the MIT License:

> Copyright (c) 2026 Miguel Rosa Zazo
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.

## RevisitTime toolkit (GPL-3.0-or-later)

`MATLAB_Code/` includes files from
[RevisitTime](https://github.com/nhcrisp/RevisitTime), copyright (C) 2017 The
University of Manchester, written by Nicholas H. Crisp and Sabrina Livadiotti:

- `RevisitCalc.m`, `RevisitGrid.m`, `RevisitPlots.m`, `ReShape.m`,
  `calcTheta.m` and `listPasses.m`, in both `MATLAB_Code/lib/` and
  `MATLAB_Code/legacy/Analitical model with wrapper 1.5/`.

These files are licensed under the GNU General Public License, version 3 or any
later version. They are not covered by the MIT License above. The full text is
in [LICENSES/GPL-3.0.txt](LICENSES/GPL-3.0.txt). `lib/RevisitCalc.m` was modified
for this project; the change is noted in the file.

The MATLAB coverage analysis calls this toolkit. Anyone who redistributes that
analysis together with the toolkit must comply with the GPL for the combined
work. The code under `python/` does not use RevisitTime.

## Thesis text and figures (all rights reserved)

The thesis document and its sources — everything under `Latex_Code/` (including
`00main.pdf`, all `.tex` files and figures), `Compiled data/`, and `Defence/` —
are © 2026 Miguel Rosa Zazo. All rights reserved. This material may not be
reproduced or redistributed without written permission from the author, except
for brief quotations with attribution in academic contexts.
