# EVENT LOST: Event-Camera Star Tracker

EVENT LOST is an open-source star tracker for neuromorphic (event) cameras: it
estimates spacecraft attitude, through time, from the event stream produced by
a star-field recording. It acquires an initial attitude lost-in-space with a
k-vector plate solver, tracks per-event with a multiplicative extended Kalman
filter (MEKF), smooths with a causal fixed-lag continuous-time SO(3) B-spline
smoother, and re-acquires automatically on tracking loss.

The repository structure, build system, CLI, and coding conventions follow
[UWCubeSat/lost](https://github.com/UWCubeSat/lost) (LOST: Open-source Star
Tracker), and the frame-agnostic core of LOST is vendored directly (see
Provenance below). LOST itself is a frame-based lost-in-space solver; all
event-domain algorithms here (event centroiding, MEKF tracking, continuous-time
smoothing, re-acquisition) are original to this project.

## Building

You need a C++17 compiler, GNU Make, `groff`, and `xxd`. Eigen 3 headers must
be available (system `eigen3` package, or unpacked under `vendor/eigen3`).

```shell
make            # debug build (ASAN enabled unless LOST_DISABLE_ASAN=1)
make release    # optimized build
make test       # unit + integration tests
make lint       # cpplint
make docs       # doxygen
```

Like LOST, the `decimal` floating-point type is `double` by default and `float`
when built with `LOST_FLOAT_MODE=1`.

## Usage

```shell
./eventlost database --help   # generate the plate-solver database
./eventlost track --help      # run the event tracking pipeline
```

## Provenance

The following files are imported from
[UWCubeSat/lost](https://github.com/UWCubeSat/lost) at commit `2d94a69f`, with
changes noted per file in their header comments:

| File | Origin |
|---|---|
| (to be filled in as files are imported) | |

Upstream LOST has no top-level LICENSE file; its Makefile carries an MIT
license header (Copyright (c) 2020 Mark Polyakov, Karen Haining, Muki Kiboigo).
This repository is licensed under GPLv3 (see LICENSE). Before any public
release, the licensing status of the imported files should be confirmed with
the upstream authors.
