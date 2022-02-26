```@meta
CurrentModule = GadgetReader
```

# GadgetReader

[`GadgetReader`](https://gitlab.lrz.de/juliacosmosims/GadgetReader.jl) provides an implementation of
[`CosmoReaderBase.jl`](https://gitlab.com/juliacosmosims/CosmoReaderBase.jl) for reading the Gadget 2 output
format for cosmological simulations, to enable working with particle and halo data.
Refer to the documentations of `CosmoReaderBase.jl` and
[`CosmoParticles.jl`](https://github.com/lucasvalenzuela/CosmoParticles.jl) for details of reading in data and
manipulating it.

## CAST Simulations

Simulations that are commonly used in the CAST group of the University Observatory of Munich are provided by
[`CASTSims.jl`](https://gitlab.com/juliacosmosims/CASTSims.jl).

## Installation

This package is only available through the local registry
[CosmoSimsRegistry](https://gitlab.com/juliacosmosims/CosmoSimsRegistry), for which access first needs to be
granted. It is recommended that an ssh key pair is created with the following command (which can be saved
as `id_rsa_github`, for example):
```
ssh-keygen -t rsa -b 4096 -m PEM
```

For the package manager to pick up on the ssh key, either `ssh-agent` has to be used, or the following two
environment variables should be set (e.g., by setting them in the `.bashrc` file with `export` in front of each
line):
```
SSH_KEY_PATH=~/.ssh/id_rsa_gitlab
SSH_PUB_KEY_PATH=~/.ssh/id_rsa_gitlab.pub
```

The package registry can be loaded from the Julia REPL with the Julia package manager:
```julia
using Pkg
pkg"registry add https://github.com/lucasvalenzuela/CosmoSimsRegistry"
```
This only needs to be done once per Julia installation.

The latest version of the package is available for Julia 1.7 and newer versions and can be installed with:
```julia
using Pkg
Pkg.add("GadgetReader")
```
