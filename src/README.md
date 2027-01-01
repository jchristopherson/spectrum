## Source Layout

[spectrum.f90](spectrum.f90) defines the `spectrum` module, which gathers the
public API from the modules in the folders below. Application code normally
needs only `use spectrum`.

| Folder | Contents |
| --- | --- |
| [core](core/README.md) | Windows, segmenting utilities, convolution, differentiation, integration and resampling. |
| [spectral](spectral/README.md) | Power and cross-spectral density, periodograms, real transforms and the STFT. |
| [filtering](filtering/README.md) | Signal filters, FIR and IIR filter design, and frequency response. |
| [frf](frf/README.md) | SISO and MIMO transfer function estimation. |
| [controls](controls/README.md) | State-space and transfer function models, discretization, controller tuning, and stability classification. |
| [modeling](modeling/README.md) | Frequency response curve fitting and system identification. |
| [fftpack](fftpack/README.md) | The underlying Fourier, cosine and sine transforms. |

Each folder's README describes its code and works through the related examples.
