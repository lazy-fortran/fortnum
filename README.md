# fortnum

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24223519.svg)](https://doi.org/10.5281/zenodo.24223519)

Numerical library for Fortran 2018: special functions, quadrature, FFTs, ODEs,
roots, linear algebra and eigenproblems, random numbers and verified
arithmetic, with derivative products for many kernels and no external
numerical dependency.

**Documentation: <https://lazy-fortran.github.io/fortnum/>**

## Install

With [fpm](https://fpm.fortran-lang.org), add to `fpm.toml`:

```toml
[dependencies]
fortnum = { git = "https://github.com/lazy-fortran/fortnum.git" }
```

CMake builds are described in the
[developer guide](https://lazy-fortran.github.io/fortnum/page/developer/building.html).

## Example

Dawson's integral F(x) = exp(-x²) ∫₀ˣ exp(t²) dt and its derivative:

```fortran
program quickstart
    use fortnum_kinds, only: dp
    use fortnum_special, only: dawson, dawson_jvp
    implicit none

    real(dp) :: tangent(1)

    call dawson_jvp([0.5_dp], [1.0_dp], tangent)
    print '(a, f18.15)', "F(0.5)  = ", dawson(0.5_dp)
    print '(a, f18.15)', "F'(0.5) = ", tangent(1)
end program quickstart
```

```text
F(0.5)  =  0.424436383502022
F'(0.5) =  0.575563616497978
```

## Documentation

- [User guide](https://lazy-fortran.github.io/fortnum/page/user/index.html):
  getting started and examples by area
- [Developer guide](https://lazy-fortran.github.io/fortnum/page/developer/index.html):
  building, testing, contributing and design
- [API reference](https://lazy-fortran.github.io/fortnum/lists/modules.html):
  every public module, type and procedure

## License and citation

MIT, see [LICENSE](https://github.com/lazy-fortran/fortnum/blob/main/LICENSE).
Cite the Zenodo record
[doi:10.5281/zenodo.24223519](https://doi.org/10.5281/zenodo.24223519), which
resolves to the latest release. `CITATION.cff` holds the metadata.
