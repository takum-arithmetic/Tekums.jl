# See LICENSE file for copyright and license details.
module Tekums

using Printf

export Tekum, InfTekum, NaRTekum

# The original tekum representation for non-special values is
#
#    t = s * (1 + f) * 3^e
#
# (as given in (16) in the original tekum paper). This can be reformulated
# as
#
#    t = [s * (1 + f)] * 3^e
#
# and because we have at most n-3 fraction trits, if we multiply by one as
# follows
#
#    t = [s * (1 + f) * 3^(N-3)] * 3^(-(N-3)) * 3^e,
#
# we obtain with m := s * (1 + f) * 3^(N-3)
#
#    t = m * 3^(e - (N-3))
# 
# where m is a signed integer. With s ∈ {-1,1} and f ∈ (-0.5,0.5) we know
# m ∈ ±(1/2,3/2)*3^(N-3) = ±(3^(N-3), 3^(N-2)) * 1/2. This can be
# reformulated as (3^(N-3))/2 < |m| < (3^(N-2))/2.
#
# But because m is an integer and powers of three are odd, we can turn the
# open into closed bounds
#
#    (3^(N-3) + 1)/2 <= |m| <= (3^(N-2) - 1)/2.
#
# For storage we store m naively, as it doesn't make a difference if we used
# an offset mantissa, so just the upper bound matters.
#
# An m-bit two's complement integer has the range {-2^(m-1),...,2^(m-1)-1},
# so we are looking for the smallest m for fixed N such that
#
#    (3^(N-2) - 1)/2 <= 2^(m-1)-1
#
# holds. We can derive
#
# <=> 3^(N-2) - 1 <= 2^m - 2
# <=> 3^(N-2) + 1 <= 2^m      | log2 is monotonic
# <=> log2(3^(N-2) + 1) <= m
# 
# And thus the smallest m is ceil(log2(3^(N-2) + 1)). The largest N covered
# with 8-, 16-, 32-, 64- and 128-bit signed integers follow as 6, 12, 22,
# 42 and 82.
# We set the actual limit of N to 78 as above that you run into issues
# in certain parts, which are indicated by comments.

#######################################################################
### Definition and Initialisation #####################################
#######################################################################
struct Tekum{N} <: AbstractFloat
	m::Union{Int8, Int16, Int32, Int64, Int128}
	e::Int16

	function Tekum{N}(m, e) where {N}
		# Validate n
		if !(N isa Int) || !iseven(N) || N < 4 || N > 78
			throw(ArgumentError("Choose an N in 4:2:78"))
		end

		# Choose the smallest signed type that fits (3^(N-2) - 1)/2
		m_type = if (N <= 6)
			Int8
		elseif (N <= 12)
			Int16
		elseif (N <= 22)
			Int32
		elseif (N <= 42)
			Int64
		else
			Int128
		end

		# Basically force m to be the type we want it to be for
		# the given N
		return new{N}((m_type)(m), e)
	end

	function Tekum{N}(s::AbstractString) where {N}
		if length(s) != N
			throw(ArgumentError("expected exactly $N trits in the string",),)
		end

		# Initialise Tekum{N}(1.0) and see its storage size
		T = Tekum{N}
		unit = one(T).m

		# Decoding the string needs more space than just the
		# mantissa m, so we widen the storage. In case of Int128,
		# limiting ourselves to 78 (instead of the theoretical
		# 82) saves us from widening in case unit is of type
		# Int128.
		W = (unit isa Int128) ? Int128 : widen(typeof(unit))

		# Parse the string
		code = zero(W)
		for c in s
			trit = if (c == 'T')
				-1
			elseif (c == '0')
				0
			elseif (c == '1')
				1
			else
				throw(ArgumentError("invalid trit $(repr(c)), expected T, 0 or 1",),)
			end
			code = W(3) * code + W(trit)
		end

		# Check the special cases
		code_infinity = div((W(3)^N - one(W)), W(2))
		if (code == -code_infinity)
			return NaRTekum(N)
		elseif (code == code_infinity)
			return InfTekum(N)
		elseif (iszero(code))
			return zero(T)
		end

		# Subtract the code for one (1T...1T), then split off the
		# regime and rest. We follow the definition
		anchor = abs(code) - div(code_infinity, W(2))
		regime, tail = divrem(anchor, W(unit), RoundNearest)
		exponent_trit_count = max(0, abs(Int(regime)) - 2)
		step = W(3)^exponent_trit_count

		if (step > unit)
			# Extend the exponent with missing zeros when N
			# is too small. We also know that there are no mantissa
			# trits, so m is just zero.
			digit, fraction = tail * div(step, unit), zero(W)
		else
			digit, fraction = divrem(
				tail,
				div(W(unit), step),
				RoundNearest,
			)
		end

		bias = (step == 1) ? regime : sign(regime)*(step + one(W))
		m = sign(code) * (unit + fraction * step)

		return T(m, bias + digit)
	end
end

# String initialisation, infer N when the caller omits it
function Tekum(s::AbstractString)
	return Tekum{length(s)}(s)
end
function Base.parse(::Type{T}, s::AbstractString) where {T <: Tekum}
	return T(s)
end

# Make sure numeric inputs only round once (384 is chosen as a safe
# boundary)
function Tekum{N}(x::Integer) where {N}
	return _from_parts(Tekum{N}, big(x), big(1))
end
function Tekum{N}(x::Rational) where {N}
	return _from_parts(Tekum{N}, big(numerator(x)), big(denominator(x)))
end
function Tekum{N}(x::AbstractIrrational) where {N}
	return Tekum{N}(BigFloat(x; precision = 384))
end

function Tekum{N}(x::AbstractFloat) where {N}
	T = Tekum{N}

	if isnan(x)
		return NaRTekum(N)
	elseif isinf(x)
		return InfTekum(N)
	elseif iszero(x)
		return zero(T)
	end

	if x isa Tekum
		# Move the mantissa to the new width while keeping its
		# exponent.
		n, d = big(x.m) * one(T).m, big(one(x).m)
		return _roundquotient(T, divrem(n, d), d, Int(x.e))
	end

	# Limit the shifts before we unpack an extreme BigFloat
	b = exponent(x)

	if (b > 300)
		return signbit(x) ? -floatmax(T) : floatmax(T)
	elseif (b < -300)
		return zero(T)
	end

	# The exact binary value is m * 2^p / d.
	m, p, d = Base.decompose(x)
	n = flipsign(big(m), d) << max(p, 0)

	return _from_parts(T, n, big(abs(d)) << max(-p, 0))
end

function Base.zero(T::Type{Tekum{N}}) where {N}
	return Tekum{N}(0, 0)
end

function Base.one(T::Type{Tekum{N}}) where {N}
	# Obtain the internal representation type; this is compiled
	# to a static expression
	I = typeof(zero(T).m)

	# At e = 0 the mantissa of one is exactly 3^(N-3).
	return Tekum{N}(I(3)^(N - 3), 0)
end

function InfTekum(N::Integer)
	# '184' is the special value for Infinity
	return Tekum{N}(0, 184)
end

function NaRTekum(N::Integer)
	# '-184' is the special value for NaR
	return Tekum{N}(0, -184)
end

# Helper function for Tekum initialisation
function _from_parts(T::Type{Tekum{N}}, n, d) where {N}
	# Validate N before using it as an exponent
	z = zero(T)

	if iszero(d)
		return InfTekum(N)
	elseif iszero(n)
		return z
	end

	# Counting the digits in base-3 puts the scaled value between
	# 1/3 and 3 times the unit.
	e = ndigits(n; base = 3) - ndigits(d; base = 3)

	if (e > _emax(T) + 1)
		return (n < 0) ? -floatmax(T) : floatmax(T)
	elseif (e < -_emax(T) - 1)
		return z
	end

	k = N - 3 - e

	if (k >= 0)
		n *= big(3)^k
	else
		d *= big(3)^(-k)
	end

	return _roundquotient(T, divrem(n, d), d, e)
end

#######################################################################
### Conversion ########################################################
#######################################################################
function Base.Rational{BigInt}(x::Tekum{N}) where {N}
	if !isfinite(x)
		throw(DomainError(x, "expected a finite Tekum"))
	elseif iszero(x)
		return zero(Rational{BigInt})
	end

	m = BigInt(x.m)
	k = Int(x.e) - (N-3)

	if (k < 0)
		return (m // big(3)^(-k))
	else
		return Rational{BigInt}(m * big(3)^k)
	end
end

function Base.BigFloat(x::Tekum{N}; precision::Integer = Base.precision(BigFloat)) where {N}
	if isnan(x)
		return BigFloat(NaN; precision)
	elseif isinf(x)
		return BigFloat(Inf; precision)
	end

	k = Int(x.e) - (N-3)

	if iszero(x)
		return BigFloat(0; precision)
	end

	# This is a lossless transformation
	m = BigFloat(x.m; precision = 384)

	power = big(3)^abs(k)
	setprecision(BigFloat, precision) do
		if (k < 0)
			return m / power
		else
			return m * power
		end
	end
end

# Make a detour via BigFloat to perform these conversions accurately
function Base.Float64(x::Tekum)
	return Float64(BigFloat(x; precision = 448))
end
function Base.Float32(x::Tekum)
	return Float32(BigFloat(x; precision = 448))
end
function Base.exponent(x::Tekum)
	return exponent(BigFloat(x; precision = 448))
end

# This actually gives the _trit_string, but we cannot be pedantic in
# an imperfect language. :P
function Base.bitstring(x::Tekum{N}) where {N}
	if isnan(x)
		return "T"^N
	elseif isinf(x)
		return "1"^N
	elseif iszero(x)
		return "0"^N
	end

	# Recover the regime, exponent digits and unpadded fraction.
	unit = one(x).m
	W = (unit isa Int128) ? Int128 : widen(typeof(unit))
	m = W(x.m)
	step = W(_spacing(x.e))
	c = ndigits(step; base = 3) - 1
	regime = W((c == 0) ? x.e : sign(x.e)*(c + 2))
	bias = (step == 1) ? regime : sign(regime)*(step + one(W))
	digit = W(x.e) - bias
	fraction = div((abs(m) - unit), step)

	# Multiply first to shorten padded exponents exactly. This works
	# only up to N = 78, because at N = 80 digit = -61 (e = 183) overflows
	# Int128 in the multiplication 'digit * unit'.
	anchor = regime * unit + div(digit * unit, step) + fraction

	# This would overflow at N = 82, both 3^N and the full signed
	# result. Fortunately, N is limited to 78.
	code = sign(m) * (anchor + ((W(3)^N - one(W)) >> 2))

	# We perform a nearest-integer division by three to obtain a
	# balanced remainder
	bytes = Vector{UInt8}(undef, N)
	for i in N:-1:1
		code, trit = divrem(code, W(3), RoundNearest)
		bytes[i] = UInt8((trit < 0) ? 'T' : (trit == 0) ? '0' : '1')
	end

	return String(bytes)
end

#######################################################################
### Addition, Subtraction, Multiplication and Division ################
#######################################################################

function Base.:+(a::Tekum{N}, b::Tekum{N}) where {N}
	T = typeof(a)

	if (!isfinite(a) || !isfinite(b))
		return isfinite(a) ? b : isfinite(b) ? a : NaRTekum(N)
	elseif iszero(a)
		return b
	elseif iszero(b)
		return a
	end

	if (a.e < b.e)
		a, b = b, a
	end

	gap = Int(a.e) - b.e

	if (gap >= N - 1)
		return a
	end

	# The constructor fixes the union member. Widen only up to Int128.
	I = typeof(zero(T).m)
	W = (I == Int128) ? Int128 : widen(I)
	ma, mb = W(a.m), W(b.m)

	# At N = 4 and N = 6 every retained alignment fits exactly in Int16.
	if (N < 8)
		return _pack(T, W(3)^gap * ma + mb, one(W), Int(b.e))
	end
	if (gap == 0)
		return _pack(T, ma + mb, one(W), Int(a.e))
	end

	# At N = 82, 3 * ma + mb can approach 6s, beyond Int128. This is why
	# we limit N to 78.
	if (gap == 1)
		return _pack(T, W(3) * ma + mb, one(W), Int(b.e))
	end

	# Starting at gap = 2, the result exponent can drop by at most
	# one. In units of that lower exponent, all candidates are integers,
	# and thus every rounding boundary is an integer or half-integer.
	# Keep the half units and use a signed quarter to record a non-zero
	# remainder.
	q, r = divrem(W(2) * mb, W(3)^(gap - 1))

	# The expression 12 * ma would overflow at N = 82 even for ma = s,
	# which is why N limited to a lower maximum value.
	return _pack(T, W(12) * ma + W(2) * q + sign(r), W(4), Int(a.e) - 1)
end

function Base.:-(a::T, b::T) where {T <: Tekum}
	return a + (-b)
end

function Base.:*(a::Tekum{N}, b::Tekum{N}) where {N}
	T = typeof(a)

	if (isnan(a) || isnan(b))
		return NaRTekum(N)
	elseif (isinf(a) || isinf(b))
		return (iszero(a) || iszero(b)) ? NaRTekum(N) : InfTekum(N)
	end

	# The product has one extra factor of 3^(N - 3).
	s = one(T).m
	qr = _muldivrem(a.m, b.m, s)
	return _roundquotient(T, qr, s, Int(a.e) + b.e)
end

function Base.:/(a::Tekum{N}, b::Tekum{N}) where {N}
	T = typeof(a)

	if (isnan(a) || isnan(b))
		return NaRTekum(N)
	elseif isinf(b)
		return isinf(a) ? NaRTekum(N) : zero(T)
	elseif iszero(b)
		return iszero(a) ? NaRTekum(N) : InfTekum(N)
	elseif isinf(a)
		return InfTekum(N)
	end

	# Restore the mantissa unit and keep the divisor positive.
	s = one(T).m
	I = typeof(s)
	x, y = a.m::I, b.m::I
	x, y = flipsign(x, y), abs(y)
	qr = _muldivrem(x, s, y)

	return _roundquotient(T, qr, y, Int(a.e) - b.e)
end

#######################################################################
### Elementary Functions ##############################################
#######################################################################

# Negation
function Base.:-(x::T) where {T <: Tekum}
	m = x.m::typeof(zero(T).m)
	return T(-m, x.e)
end

# Inversion
function Base.inv(x::Tekum)
	return one(x) / x
end

# Power
function Base.:^(x::Tekum, k::Int)
	return (k < 0) ? inv(x)^unsigned(-k) : Base.power_by_squaring(x, k)
end

# For the rest we cast to BigFloat and send it through the existing
# machinery. It's slow but exact.
function _elementary(f, x::Tekum{N}) where {N}
	T = typeof(x)

	# We use 384 bits (six 64-bit limbs) to make sure we are
	# conservatively within our error range
	setprecision(BigFloat, 384) do
		y = try
			f(BigFloat(x))
		catch err
			if err isa DomainError
				return NaRTekum(N)
			else
				rethrow()
			end
		end

		# Handle special cases
		if isinf(y) && isfinite(x) && (f === exp || f === expm1)
			return signbit(y) ? -floatmax(T) : floatmax(T)
		else
			return T(y)
		end
	end
end

for f in
	(:sqrt, :cbrt, :sin, :cos, :tan, :asin, :acos, :atan, :exp, :expm1, :log, :log2, :log10, :log1p)
	@eval Base.$f(x::Tekum) = _elementary($f, x)
end

#######################################################################
### Helper Functions ##################################################
#######################################################################

# The largest finite 4-trit word, 1110, has regime 6 and exponent
# digit 1 padded to 1000. Thus its exponent is (3^4 + 1) + 3^3 = 109.
# A similar argument is used for tekum6 and tekum8.
function _emax(::Type{<:Tekum})
	return 183
end
function _emax(::Type{Tekum{4}})
	return 109
end
function _emax(::Type{Tekum{6}})
	return 172
end
function _emax(::Type{Tekum{8}})
	return 182
end

function Base.floatmin(T::Type{Tekum{N}}) where {N}
	return Tekum{N}(_bounds(T, -_emax(T))[1], -_emax(T))
end

function Base.floatmax(T::Type{Tekum{N}}) where {N}
	return Tekum{N}(_bounds(T, _emax(T))[2], _emax(T))
end

function Base.isnan(x::Tekum)
	return (x.e == -184)
end
function Base.isinf(x::Tekum)
	return (x.e == 184)
end
function Base.isfinite(x::Tekum)
	return (abs(x.e) <= 183)
end
function Base.iszero(x::Tekum)
	return (x.m == 0 && x.e == 0)
end
function Base.signbit(x::Tekum)
	return (x.m < 0)
end
function Base.abs(x::Tekum)
	return signbit(x) ? -x : x
end
function Base.eps(T::Type{Tekum{N}}) where {N}
	return Tekum{N}(one(T).m, 3 - N)
end

function Base.promote_rule(::Type{Tekum{M}}, ::Type{Tekum{N}}) where {M, N}
	return Tekum{max(M, N)}
end
function Base.promote_rule(::Type{T}, ::Type{S}) where {T <: Tekum, S <: Integer}
	return T
end
function Base.promote_rule(::Type{T}, ::Type{S}) where {T <: Tekum, S <: Rational}
	return T
end
function Base.promote_rule(::Type{T}, ::Type{S}) where {T <: Tekum, S <: Union{Float32, Float64}}
	return T
end

# NaR sorts first. Like Julia NaN it is unordered under numeric comparisons.
function Base.isless(a::T, b::T) where {T <: Tekum}
	if !isfinite(a)
		return (isnan(a) && !isnan(b))
	elseif !isfinite(b)
		return isinf(b)
	end

	# Compare mantissas directly across signs and within one exponent.
	# For negative numbers the larger exponent comes first.
	if (sign(a.m) != sign(b.m) || a.e == b.e)
		return (a.m < b.m)
	end

	return (a.m < 0) ? (a.e > b.e) : (a.e < b.e)
end

function Base.:(==)(a::T, b::T) where {T <: Tekum}
	return (!isnan(a) && (a === b))
end
function Base.:<(a::T, b::T) where {T <: Tekum}
	return (!isnan(a) && !isnan(b) && isless(a, b))
end
function Base.:<=(a::T, b::T) where {T <: Tekum}
	return ((a == b) || (a < b))
end

# We need to accomodate the NaN and Inf semantics for mixed comparisons,
# hashing and display.
function _exact_or_special(x::Tekum)
	return isfinite(x) ? Rational{BigInt}(x) : isnan(x) ? NaN : Inf
end
function Base.decompose(x::Tekum)
	return Base.decompose(_exact_or_special(x))
end

# The default AbstractFloat == Rational assumes a binary radix.
function Base.:(==)(x::Tekum, y::Rational)
	return (_exact_or_special(x) == y)
end

for op in (:(==), :(<), :(<=))
	@eval begin
		Base.$op(x::Tekum, y::Union{Integer, Float32, Float64}) =
			$op(_exact_or_special(x), y)
		Base.$op(y::Union{Integer, Float32, Float64}, x::Tekum) =
			$op(y, _exact_or_special(x))
	end
end

function Base.show(io::IO, x::Tekum{N}) where {N}
	# 2 extra digits is a safety boundary and our 'starting value'
	digits = precision(x; base = 10) + 2
	y = BigFloat(x; precision = 384)
	str_optimal = @sprintf("%.*g", digits, y)

	# Reduce the original value down to fewer and fewer decimal digits
	# until the round-trip-conversion fails. Then we take the previous
	# value.
	for k in (digits - 1):-1:1
		str_candidate = @sprintf("%.*g", k, y)

		# We want it to be shorter than the current optimal candidate.
		if (ncodeunits(str_candidate) >= ncodeunits(str_optimal))
			continue
		end

		# Exit if our candidate leads to a loss of exactness in
		# the representation.
		if (Tekum{N}(BigFloat(str_candidate; precision = 384)) !== x)
			break
		end

		# Overwrite optimum, as we found a new one
		str_optimal = str_candidate
	end

	# Given we go beyond Float64 precision, we may need to be explicit
	# with a BigFloat to preserve x. But only do this is if the
	# accuracy provided by the BigFloat statement actually is
	# necessary to uniquely identify the value.
	f = parse(Float64, str_optimal)
	if (Tekum{N}(f) === x)
		literal = string(f)

		if (length(literal) < length(str_optimal))
			# The literal is even shorter than the optimal
			# string derived before, so we take it.
			str_optimal = literal
		end
	else
		# We need to explicitly specify a BigFloat literal, so
		# we wrap the previously derived literal into a BigFloat
		# declaration.
		str_optimal = string(
			"BigFloat(",
			repr(str_optimal),
			"; precision = 384)",
		)
	end

	# Within an array we don't need to print the element type for
	# each element.
	if get(io, :typeinfo, Any) === typeof(x)
		return print(io, str_optimal)
	else
		print(io, "Tekum{", N, "}(", str_optimal, ")")
	end
end

function Base.print(io::IO, x::Tekum)
	return show(io, MIME"text/plain"(), x)
end

# Count the leading trit. The type reports its maximum precision and a
# value reports its local precision (depending on the tapering).
function Base.precision(::Type{T}; base::Integer = 2) where {T <: Tekum}
	return precision(one(T); base)
end

function Base.precision(x::T; base::Integer = 2) where {T <: Tekum}
	s = one(T).m

	# 3s can exceed the storage type even though s fits, but Int128
	# is safe due to us limiting ourselves to N = 78 instead of N = 82
	W = (s isa Int128) ? Int128 : widen(typeof(s))

	return ndigits(div(3 * W(s), min(W(s), _spacing(x.e))); base) - 1
end

function Base.nextfloat(x::Tekum{N}) where {N}
	T = typeof(x)

	if !isfinite(x)
		return x
	elseif iszero(x)
		return floatmin(T)
	end

	lo, hi, step = _bounds(T, x.e)
	m = oftype(step, x.m)

	if (m == hi)
		if (x.e == _emax(T))
			return InfTekum(N)
		end

		e = _adjacent_exponent(T, x.e, 1)

		return T(_bounds(T, e)[1], e)
	elseif (m == -lo)
		if (x.e == -_emax(T))
			return zero(T)
		end

		e = _adjacent_exponent(T, x.e, -1)

		return T(-_bounds(T, e)[2], e)
	end

	return T(m + step, x.e)
end

function Base.prevfloat(x::T) where {T <: Tekum}
	return (isinf(x)) ? floatmax(T) : -nextfloat(-x)
end

function Base.eps(x::Tekum{N}) where {N}
	T = typeof(x)

	if !isfinite(x)
		return NaRTekum(N)
	end

	y = abs(x)

	if (y == floatmax(T))
		return y - prevfloat(y)
	end

	return max(nextfloat(y) - y, y - prevfloat(y))
end

# The regime uses c exponent trits, so stored significands are multiples of 3^c.
function _spacing(e)
	step = 1

	while (2 * (abs(e) - 1) > 3 * step)
		step *= 3
	end

	return step
end

function _has_exponent(unit, e)
	# Omitted exponent trits are zero. The digit must be a multiple of
	# 3^(c-(N-3)), and the bias 3^c + 1 is congruent to 1 modulo that power.
	step = _spacing(e)

	return (step <= unit || iszero(rem(abs(e)-1, step / unit)))
end

function _adjacent_exponent(T::Type{Tekum{N}}, e, direction) where {N}
	e += direction

	while (N < 8 && !_has_exponent(one(T).m, e))
		e += direction
	end

	return e
end

# The first and last exponent blocks are cut short by the anchor limits.
function _bounds(::Type{T}, e) where {T <: Tekum}
	s = one(T).m
	W = (s isa Int128) ? Int128 : widen(typeof(s))

	step = min(W(s), W(_spacing(e)))
	lo, hi = (s + step) >> 1, (W(3)*s - step) >> 1
	tail = max(zero(W), (s - W(5 * 3^5)) >> 2)
	if (e == -_emax(T))
		lo = s - tail
	elseif (e == _emax(T))
		hi = s + tail
	end

	return lo, hi, step
end

# This performs divrem(x * y, d) for signed mantissas and a positive
# divisor. We keep the widened result, as for instance at N = 12 the
# quotient may exceed typemax(Int16).
@inline function _muldivrem(x::I, y::I, d::I) where {I <: Union{Int8, Int16, Int32, Int64, Int128}}
	return divrem(widemul(x, y), widen(d))
end

# 'mul_hi', used in the subsequent function, was renamed and moved in Julia
# 1.13, so include this check to not have to rely on Julia 1.13 or higher
# to be installed.
@static if isdefined(Base, :mul_hi)
	import Base: mul_hi
else
	import Base.MultiplicativeInverses: _mul_high as mul_hi
end

# We handle Int128 separately, as we don't want to widen into a BigInt.
# Instead, we divide the two-word magnitude using high and low division.
# We restore the product sign to both quotient and remainder.
function _muldivrem(a::Int128, b::Int128, divisor::Int128)
	x, y, d = unsigned(abs(a)), unsigned(abs(b)), unsigned(divisor)
	hi, lo = mul_hi(x, y), x * y

	# At this point hi < d and leading_zeros(d) > 0 holds
	q, r = zero(x), hi
	bits = 8 * sizeof(x)
	left = bits
	while (left > 0)
		# We bring down as many bits as fit. As the divisor fits
		# into a signed word, the remainder always has at least
		# one free bit.
		k = min(left, leading_zeros(r))
		digit, r = divrem((r << k) | (lo >> (bits-k)), d)
		q = (q << k) | digit
		lo <<= k
		left -= k
	end

	# With s = 3^(N - 3), both a * b / s and a * s / b have magnitude
	# strictly smaller than 3s.
	sg = sign(a) * sign(b)

	return sg * Int128(q), sg * Int128(r)
end

function _roundquotient(T::Type{Tekum{N}}, (q, r), d, e) where {N}
	limit = _emax(T)

	if (iszero(q) && iszero(r))
		return zero(T)
	elseif (e >= limit + 2)
		return (q < 0) ? -floatmax(T) : floatmax(T)
	elseif (e <= -limit - 2)
		return zero(T)
	end

	# The products are already widened. For BigInt inputs it holds
	# |q| < 3 * one(T).m, so we can finish in Int128 after reducing
	# the remainder
	W = (q isa BigInt) ? Int128 : typeof(q)

	# For N = 4 or N = 6 keep the exact fraction if normalisation
	# could reach the last complete exponent block in one step.
	if (N < 8 && abs(e) + 1 >= (3 * one(T).m + 1) / 2)
		n = q * d + r
		k = clamp(e, -limit, limit)
		return _pack(T, n*W(3)^max(e-k, 0), d*W(3)^max(k-e, 0), k)
	end
	# Keep one extra trit and the sign of the remaining fraction.
	# The two-word product would still fit at N=82, but 6r can overflow
	# here. For division q can approach 3s, so 12q can overflow even at N=80.
	f, tail = divrem(oftype(r, 6)*r, d)
	m = W(12)*W(q) + W(2)*W(f) + W(sign(tail))
	den = W(4) * W(3)^max(0, 1-e-limit)
	return _pack(T, m, den, max(e-1, -limit))
end

# Round (n/d) * 3^(e - (N-3)) once. d is positive and e starts in range.
# With s = 3^(N-3), typemax(Int128) is about 280s at N=78, 31s at N=80
# and 3.45s at N=82. The intermediate products below need this head room.
function _pack(T::Type{Tekum{N}}, n::W, d::W, e) where {N, W <: Integer}
	if iszero(n)
		return zero(T)
	end

	s, limit = one(T).m, _emax(T)
	sg = sign(n)
	n = abs(n)

	# At N = 82, adding one to itself gives n = 2s, so even 2n overflows.
	while (e > -limit && W(2) * n < s * d)
		n *= W(3)
		e -= 1
	end

	# For 1 * 1, _roundquotient ensures n = 12s and d = 4. After one
	# iteration d = 12, so the next 3*s*d is 36s, beyond Int128 at N=80.
	while (e < limit && W(2)*n >= W(3) * s * d)
		d *= W(3)
		e += 1
	end

	# Only four- and six-trit words have gaps. The last complete exponent
	# block ends at (s+1) + (s-1) / 2, which is 5 or 41 respectively.
	if (N < 8 && abs(e) >= (3s + 1) ÷ 2 && e > -limit)
		# All values here are powers of three. Normalization gives
		# x < 1.5 * 3^e, so any power above e is too far away.
		prev = _adjacent_exponent(T, e, -1)

		if _has_exponent(s, e)
			# Round the threshold up since 2n is integral. At N = 4 the
			# largest exponent gap is 27, so the power needs more than Int16.
			midpoint = s*d + cld(s*d, Int64(3)^(e-prev))
			W(2)*n >= midpoint && return Tekum{N}(sg * s, e)
		end

		return Tekum{N}(sg * s, prev)
	end

	# At a block boundary the two nearest values can have different spacings.
	# For N=78 the fixed-width paths have n < 36s and d <= 36. Even the
	# midpoint comparisons below fit, since 216s fits in Int128.
	lo, hi, step = _bounds(T, e)

	if (n < lo * d)
		if (e == -limit)
			return if (W(2) * n < lo * d)
				zero(T)
			else
				Tekum{N}(sg * lo, e)
			end
		end

		prev = _bounds(T, e-1)[2]

		return if (W(6) * n < (prev + W(3)*lo)*d)
			Tekum{N}(sg * prev, e - 1)
		else
			Tekum{N}(sg * lo, e)
		end
	elseif (n > hi * d)
		if (e == limit)
			return Tekum{N}(sg * hi, e)
		end
		next = _bounds(T, e + 1)[1]

		return if (W(2) * n < (hi + W(3) * next) * d)
			Tekum{N}(sg * hi, e)
		else
			Tekum{N}(sg * next, e + 1)
		end
	end

	m = (step == 1 && d == 1) ? n : step * div(n, step * d, RoundNearestTiesAway)

	return Tekum{N}(sg * m, e)
end

end
