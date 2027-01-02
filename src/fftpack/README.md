## FFTPACK

This folder contains the Fourier transform kernels on which the rest of the
library is built. It is derived from Paul Swarztrauber's FFTPACK, with a modern
interface following
[fortran-lang/fftpack](https://github.com/fortran-lang/fftpack). It is excluded
from the generated API documentation.

### Organization

| Source | Contents |
| --- | --- |
| [fftpack.f90](fftpack.f90) | The `fftpack` module interfaces. |
| `fftpack_*.f90` | Submodules implementing the modern interfaces. |
| `zfft*`, `cfft*`, `passf*`, `passb*` | Complex transforms. |
| `dfft*`, `rfft*`, `radf*`, `radb*` | Real transforms. |
| `dzfft*`, `ezfft1.f90` | Simplified real transforms returning sine and cosine coefficients. |
| `dcos*`, `dsin*`, `cosq*`, `sint1.f90` | Cosine and sine transforms. |
| [rk.f90](rk.f90) | The real kind used by the package. |

### Routines Exported by `spectrum`

| Routine | Description |
| --- | --- |
| `fft(x, n)`, `ifft(x, n)` | Complex forward and backward transforms returning a new array. |
| `fftshift(x)`, `ifftshift(x)` | Move the zero-frequency term to the center of a spectrum, and back. |
| `zffti`, `zfftf`, `zfftb` | Initialize, forward and backward in-place complex transforms. |
| `dffti`, `dfftf`, `dfftb` | Initialize, forward and backward in-place real transforms. |

The `rfft` and `irfft` exported by `spectrum` come from the
[spectral folder](../spectral/README.md#fourier-transforms) and use complex
one-sided results. They differ from the routines of the same name in the
`fftpack` module, which use FFTPACK's packed real format.

No transform is normalized: a forward transform followed by a backward transform
multiplies the data by its length.

### Usage

The allocating interface is the simplest:

```fortran
z = fft(cmplx(x, 0.0d0, real64))
y = real(ifft(z), real64) / size(x)
```

For repeated transforms of one length, initialize a work array once and
transform in place:

```fortran
real(real64) :: r(n), wsave(2 * n + 15)

call dffti(n, wsave)
call dfftf(n, r, wsave)    ! r now holds the packed transform
call dfftb(n, r, wsave)
r = r / n
```

The complex routines `zffti`, `zfftf` and `zfftb` need a work array of length
`4 * n + 15`.

The packed real format stores the DC term first, followed by real and imaginary
pairs, and, for even `n`, ends with the real Nyquist term. Use
`unpack_real_transform` to convert it to complex form.

For a use of these transforms, see the
[window comparison](../core/README.md#comparing-windows).
