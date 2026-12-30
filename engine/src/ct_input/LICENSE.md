# Celeritas 0.7.1 attribution

The five StudioCtParams, StudioFramework, StudioModel and StudioProblem source
and header files adapt the Celeritas setup and ORANGE JSON factory sources
listed in version.json. This distribution uses their MIT license option.
Studio changed the local names and include paths, routed only the non-optical
CT setup to the native array decoder and omitted the upstream optical-only
problem definition. The installed geometry implementation remains in use.
The unmodified notices below are reproduced from licenses/Celeritas.txt and
licenses/MIT-Celeritas.txt in Studio.

Intellectual Property Notice
----------------------------

Celeritas is licensed under the Apache License, Version 2.0 (LICENSE-APACHE
or http://www.apache.org/licenses/LICENSE-2.0) or the MIT license,
(LICENSE-MIT or http://opensource.org/licenses/MIT), at your option.

Copyrights and patents in the Celeritas project are retained by contributors.
No copyright assignment is required to contribute to Celeritas, but by
submitting content in a pull request, you are confirming that you have the
right to make your contribution to Celeritas, and that if you are making your
contribution in the course of your employment, that such contributions are
authorized by your employer.

Celeritas was originally developed in 2020 by developers at Oak Ridge National
Laboratory (UT-Battelle, LLC), Fermi National Accelerator Laboratory
(Fermi Research Alliance, LLC), Argonne National Laboratory
(UChicago Argonne, LLC), and Lawrence Berkeley National Laboratory (University
of California).


SPDX usage
----------

Individual files contain SPDX tags instead of the full license text.
This enables machine processing of license information based on the SPDX
License Identifiers that are available here: https://spdx.org/licenses/

Files that are dual-licensed as Apache-2.0 OR MIT contain the following
text in the license header:

    SPDX-License-Identifier: (Apache-2.0 OR MIT)


Software derived from external sources used in Celeritas
--------------------------------------------------------

Certain files in Celeritas are derived from external projects. The top of each
such file contains the attribution, the license's SPDX identifier, and a link
to the license. Full copies of the licenses are included in the online user
documentation.

MIT License

Copyright Celeritas contributors (see Celeritas.txt)

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of
the Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
