# WignerD

Provides routines to return the Wigner D-matrix

$$
\begin{equation}
D^j_{m'm}(\alpha,\beta,\gamma) = e^{-im'\alpha} d^j_{m'm}(\beta) e^{-im\gamma}
\end{equation}
$$

and the d-matrix

$$
\begin{equation}
\begin{aligned}
    d^j_{m'm}(\beta) &=
    \sqrt{ (j+m')!(j-m')!(j+m)!(j-m)! }
    \\
    &\quad \times
    \sum\limits_{s = s_\text{min}}^{s_\text{max}}
    \left[
        \frac{
            (-1)^{m'-m+s} \left(\cos \frac{\beta}{2}\right)^{2j+m-m'-2s} \left(\sin \frac{\beta}{2}\right)^{m'-m+2s}
        }{
            (j+m-s)!s!(m'-m+s)!(j-m'-s)!
        }
    \right]
\end{aligned}
\end{equation}
$$

for a given value of the angular momentum j.
By default, these are calculated via matrix diagonalization using the method of Feng <i>et al.</i> [[1](#1)], but the use of the analytic expression for the d-matrix can be forced as well.
The analytic expression loses precision from cancellation at large j, so it's only used up to j=20.
Above that, diagonalization will be used, even if you chose the analytic route.

### Dependencies
- [*optional*] The [Fortran Package Manager (fpm)](https://github.com/fortran-lang/fpm) for easy building.
- BLAS and LAPACK (`DSTEVD`, `DGEMM`).
  By default, `fpm.toml` links `["lapack", "blas"]`, i.e. whatever your system provides under those names.
  Optimized implementations like OpenBLAS, MKL are typically much faster than reference implementations, so if you have one installed, you can link to it explicitly in `fpm.toml`, e.g.
```toml
[build]
link = ["openblas"]
# link = ["mkl_rt"]
```


### Building with [fpm](https://github.com/fortran-lang/fpm)
In the package directory, run

    $ fpm build --profile release

The archive file `libwignerd.a` and several `.mod` files will be placed in the generated `build` subdirectory.

### Building without [fpm](https://github.com/fortran-lang/fpm)
Assuming you have a local installation of BLAS and LAPACK (e.g. OpenBLAS) and that your linker program knows where to find it, just run the provided compile script:

    $ ./compile

The default compiler is `gfortran`.
The archive file `libwignerd.a` and several `.mod` files will be placed in the generated `build/lib` and `build/mod` subdirectories.
These will be needed for reference by another program.

### Testing
Tests check explicit values of the d-matrix, symmetries, orthogonality, closed forms at large j, and the fallback from the analytic route to diagonalization.
Just run

    $ fpm test [--profile release]

### Installation
If you built with the `compile` script and want to use this in your project, you will need to tell the compiler where the generated `.mod` files and `libwignerd.a` are when building your project.
This is also true with fpm, but you can still run `fpm install --profile release --prefix pfx`, where `pfx` is some folder prefix (e.g., /home/your/name/.local), and the following will be generated: `pfx/lib/libwignerd.a`,`pfx/include/*.mod`.
Of course, if you use `fpm`, then you can just include this as a dependency in four `fpm.toml`

## Usage

To use this project within your [fpm](https://github.com/fortran-lang/fpm) project, add the following to your `fpm.toml` file:

    [dependencies]
    wignerd = { git = "https://github.com/banana-bred/WignerD" }

Otherwise, you will just need the generated archive and mod files mentioned above.
Don't forget to tell your compiler where they are.

### Available routines/interfaces/procedures
The module `wignerd` contains the following public interfaces, which can be accessed via the `use` statement :

| interface               | description |
| ----------------------- | ----------- |
| `wigner_d(...)`         | This is an interface wrapper for `wigner_little_d` and `wigner_big_d`, depending on the number of arguments that you provide.|
| `wigner_little_d(...)`  | Returns the d-matrix via the analytic expression or matrix diagonalization. See [docs](https://banana-bred.github.io/WignerD/) for details.|
| `wigner_big_D(...)`     | Returns the D-matrix via the analytic expression or matrix diagonalization. See [docs](https://banana-bred.github.io/WignerD/) for details.|

More info on input/output types and examples are given in the [docs](https://banana-bred.github.io/WignerD/).

#### Happy rotating !

---

## Reference(s)

<a id="1">[1]</a>
X. M. Feng, P. Wang, W. Yang, and G. R. Jin,
*High-precision evaluation of Wigner's \(d\) matrix by exact diagonalization*,
Phys. Rev. E. 2015, 92, 043307,
URL: [https://doi.org/10.1103/PhysRevE.92.043307](https://doi.org/10.1103/PhysRevE.92.043307)
