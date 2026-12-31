---
layout: page
title: About
permalink: /about/
---

Ice sheets and the ocean affect each other. Ocean water melts floating ice
shelves from below, which influences the flow of the grounded ice behind them,
while the changing shape of the ice and the meltwater it releases alter the
ocean circulation in the cavity beneath. Studying these feedbacks with computer
models means running an ice sheet model and an ocean model together, exchanging
information as they go.

FISOC handles that exchange. It is modular, so different ice and ocean models
can be swapped in, and it is built on the
[Earth System Modeling Framework (ESMF)](https://earthsystemmodeling.org/).

## Models

The code includes interfaces to:

- **Ice:** Elmer/Ice
- **Ocean:** ROMS, FVCOM, and LADDIE (in development)

## Links

- [Source code](https://github.com/RupertGladstone/FISOC) (GPL v2). The `devel`
  branch is the active one.
- [Model description paper](https://doi.org/10.5194/gmd-14-889-2021)
- [Manual](https://www.overleaf.com/read/tzdxwkvkkrmm#3784f9) on Overleaf. It may
  not reflect the latest version of the code.

Questions are welcome through
[GitHub issues](https://github.com/RupertGladstone/FISOC/issues).
