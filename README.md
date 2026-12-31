# Tekums.jl

This Julia package implements [tekum arithmetic](https://arxiv.org/abs/2512.10964)
(ternary takums), the first well-defined balanced ternary floating-point format.
The generic data type `Tekum{N}` is defined, where `N` is the number of trits.

The implementation is native Julia and uses machine-native integers
(signed and unsigned `int8` through `int128`) for the elementary operations.
For everything else, BigFloats are used as an intermediate layer.

This package allows the evaluation of tekums in real-world numerical
applications. This holds special value to assess the performance of the
emerging balanced ternary computing devices, and the technology in general.

## Usage

The `Tekum{N}` type has been implemented as a subtype of `AbstractFloat`
and was designed to behave as much as a native type as possible.

```julia
julia> using Tekums

julia> x = Tekum{16}(8.442)
Tekum{16}(8.442)

julia> exp(x)
Tekum{16}(4637.8)
```

A wide range of functions are implemented for the number types. If you
find a floating-point function you need that is not yet implemented, please
raise an issue.

## Author and License

Takums.jl is developed by Dr. Laslo Hunhold and licensed under the ISC
license. See LICENSE for copyright and license details.
