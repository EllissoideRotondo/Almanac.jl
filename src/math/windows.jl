# Windows: sets of disjoint closed intervals, as the `wn*` routines of CSPICE. A window is a
# plain Julia object with no cell and no size limit, so SPICE(WINDOWEXCESS) cannot occur.

"""
    Window()
    Window(endpoints)

A set of disjoint closed intervals of the real line. It takes the place of the
double-precision window cell of CSPICE.

`Window()` is empty. `Window(endpoints)` takes the pairs `left₁, right₁, left₂, right₂, …`.
The pairs can be in any order and can overlap; they are sorted and merged, as
[`wnvald!`](@ref) does. `endpoints` is copied.

A `Window` is an `AbstractVector{Float64}` of its endpoints in increasing order, so
`w[k]`, `length(w)` and iteration work. `length(w)` counts the endpoints, two per
interval; [`wncard`](@ref) counts the intervals. The field `data` holds the endpoints. A window
has no size limit, so the CSPICE error `SPICE(WINDOWEXCESS)` cannot occur. A `Window`
is not safe for concurrent mutation.

Throws `SpiceError(:unmatchendpts)` if the number of endpoints is odd, and
`SpiceError(:badendpoints)` if a pair has `left > right`.

# Examples
```jldoctest
julia> w = Window([1, 3, 7, 11, 2, 5])
4-element Window:
  1.0
  5.0
  7.0
 11.0

julia> wncard(w)
2
```

See also [`wninsd!`](@ref), [`wnunid`](@ref), [`wnfetd`](@ref), [`wnsumd`](@ref).
"""
struct Window <: AbstractVector{Float64}
    data::Vector{Float64}
    Window() = new(Float64[])
    Window(endpoints::AbstractVector{<:Real}) = wnvald!(new(_vec_of(Float64, endpoints)))
    # The internal constructor of `_window_of`: it takes `data` as it is.
    Window(data::Vector{Float64}, ::Val{:valid}) = new(data)
end

Base.size(w::Window) = size(w.data)
Base.getindex(w::Window, i::Int) = w.data[i]
Base.IndexStyle(::Type{Window}) = IndexLinear()
Base.copy(w::Window) = _window_of(copy(w.data))
Base.empty!(w::Window) = (empty!(w.data); w)
Base.:(==)(a::Window, b::Window) = a.data == b.data

"Window that takes the endpoint vector `d`, which must already be valid (no check), without a copy; the caller must not use `d` after."
_window_of(d::Vector{Float64}) = Window(d, Val(:valid))

"""
    card(x) -> Int

Return the number of elements of `x`, as
`card_c` of CSPICE gives for a cell.

For a [`Window`](@ref) this is the number of endpoints, which is twice the number of
intervals. For another vector, such as the IDs that [`spkobj`](@ref) returns, it is the
length.

See also [`wncard`](@ref).

# References

- [NAIF documentation of `card_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/card_c.html)
"""
card(x::AbstractVector) = length(x)

"""
    wncard(window) -> Int

Return the number of intervals of `window`, as
`wncard_c` of CSPICE.

See also [`card`](@ref), [`wnfetd`](@ref).

# References

- [NAIF documentation of `wncard_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wncard_c.html)
"""
wncard(w::Window) = length(w.data) ÷ 2

"""
    wninsd!(window, left, right) -> window

Insert the interval [`left`, `right`] into `window` and return `window`, as
`wninsd_c`
of CSPICE.

The new interval is merged with each interval that it overlaps or touches. The window
is the first argument; CSPICE has it last.

Throws `SpiceError(:badendpoints)` if `left > right`.

# Examples
```jldoctest
julia> w = Window([1, 3, 7, 11]);

julia> wninsd!(w, 3, 5) == Window([1, 5, 7, 11])
true
```

See also [`wnunid`](@ref), [`wnvald!`](@ref).

# References

- [NAIF documentation of `wninsd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wninsd_c.html)
"""
function wninsd!(w::Window, left::Real, right::Real)
    l = Float64(left)
    r = Float64(right)
    l > r && throw(
        SpiceError(
            :badendpoints,
            "wninsd!: left endpoint $l is greater than right endpoint $r"
        )
    )
    d = w.data
    card = length(d)
    if card == 0 || l > d[card]
        push!(d, l, r)
        return w
    end
    # First interval whose right endpoint is not less than `l`: the last one if `l` is in
    # it, which keeps a window built in order linear.
    i = l >= d[card - 1] ? card : 2
    while i <= card && d[i] < l          # invariant: intervals before i end before l
        i += 2
    end
    if r < d[i - 1]
        # The new interval lies strictly between two intervals (or before the first).
        splice!(d, (i - 1):(i - 2), (l, r))
        return w
    end
    # The `min` and `max` of f2c, which differ from Julia's on a NaN and on signed zeros.
    d[i - 1] = _f2c_min(l, d[i - 1])
    d[i] = _f2c_max(r, d[i])
    j = i + 2
    while j <= card && d[j] <= d[i]      # invariant: intervals i+2 .. j-2 are swallowed
        j += 2
    end
    if j <= card && d[i] >= d[j - 1]
        d[i] = d[j]
        j += 2
    end
    while j <= card                      # invariant: d[1:i] is final; j is the next to keep
        i += 2
        d[i - 1] = d[j - 1]
        d[i] = d[j]
        j += 2
    end
    resize!(d, i)
    return w
end

"""
    wnvald!(window) -> window

Sort and merge the endpoint pairs in `window.data` to make a valid window, and return
`window`, as
`wnvald_c` of CSPICE.

The pairs can be in any order and can overlap. `Window(endpoints)` calls this, so it is
necessary only after a direct change of `window.data`.

Throws `SpiceError(:unmatchendpts)` if the number of endpoints is odd, and
`SpiceError(:badendpoints)` if a pair has `left > right`.

See also [`Window`](@ref), [`wninsd!`](@ref).

# References

- [NAIF documentation of `wnvald_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnvald_c.html)
"""
function wnvald!(w::Window)
    pairs = copy(w.data)
    n = length(pairs)
    isodd(n) && throw(
        SpiceError(
            :unmatchendpts,
            "wnvald!: the window has an odd number of endpoints ($n)"
        )
    )
    for i in 1:2:n
        pairs[i] > pairs[i + 1] && throw(
            SpiceError(
                :badendpoints,
                "wnvald!: left endpoint $(pairs[i]) is greater than right endpoint $(pairs[i + 1])"
            )
        )
    end
    empty!(w.data)
    for i in 1:2:n                       # invariant: w is a valid window of pairs 1 .. i-1
        wninsd!(w, pairs[i], pairs[i + 1])
    end
    return w
end

"""
    wnunid(a, b) -> Window

Return the union of the windows `a` and `b`, as
`wnunid_c` of CSPICE.

!!! warning "Difference from CSPICE"
    If the first two left endpoints that the call compares include a NaN, the interval
    of `b` comes first. CSPICE can then loop forever.

# Examples
```jldoctest
julia> a = Window([1, 3, 7, 11]); b = Window([2, 8]);

julia> wnunid(a, b) == Window([1, 11])
true

julia> wnintd(a, b) == Window([2, 3, 7, 8])
true

julia> wndifd(a, b) == Window([1, 2, 8, 11])
true

julia> wncomd(a, 0, 10) == Window([0, 1, 3, 7])
true
```

See also [`wnintd`](@ref), [`wndifd`](@ref), [`wncomd`](@ref), [`wninsd!`](@ref).

# References

- [NAIF documentation of `wnunid_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnunid_c.html)
"""
function wnunid(a::Window, b::Window)
    A, B = a.data, b.data
    acard, bcard = length(A), length(B)
    c = Float64[]
    ap = 1
    bp = 1
    stop = -Inf
    usea = false
    while ap < acard || bp < bcard       # invariant: c is the union of the intervals taken
        # As `wnunid_`: a NaN endpoint fails both tests and keeps the previous choice.
        if ap > acard || bp > bcard
            usea = bp > bcard
        elseif A[ap] < B[bp]
            usea = true
        elseif B[bp] <= A[ap]
            usea = false
        end
        lo, hi = usea ? (A[ap], A[ap + 1]) : (B[bp], B[bp + 1])
        if lo <= stop && !isempty(c)
            c[end] = _f2c_max(c[end], hi)
        else
            push!(c, lo, hi)
        end
        stop = c[end]
        usea ? (ap += 2) : (bp += 2)
    end
    return _window_of(c)
end

"""
    wnintd(a, b) -> Window

Return the intersection of the windows `a` and `b`, as
`wnintd_c` of CSPICE.

Two intervals that share only an endpoint give the interval of that one point.

!!! warning "Difference from CSPICE"
    If the first two right endpoints that the call compares include a NaN, the interval
    of `b` comes first. The result of CSPICE is then undefined.

See also [`wnunid`](@ref), which has an example, and [`wndifd`](@ref).

# References

- [NAIF documentation of `wnintd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnintd_c.html)
"""
function wnintd(a::Window, b::Window)
    A, B = a.data, b.data
    acard, bcard = length(A), length(B)
    c = Float64[]
    ap = 1
    bp = 1
    usea = false
    while ap < acard && bp < bcard       # invariant: c holds the common parts found so far
        # As `wnintd_`: a NaN endpoint fails both tests and keeps the previous choice.
        if A[ap + 1] < B[bp + 1]
            usea = true
        elseif B[bp + 1] <= A[ap + 1]
            usea = false
        end
        if usea
            A[ap + 1] >= B[bp] && push!(c, _f2c_max(B[bp], A[ap]), A[ap + 1])
            ap += 2
        else
            B[bp + 1] >= A[ap] && push!(c, _f2c_max(A[ap], B[bp]), B[bp + 1])
            bp += 2
        end
    end
    return _window_of(c)
end

"""
    wndifd(a, b) -> Window

Return the difference of the windows `a` and `b`, as
`wndifd_c` of CSPICE.

The result holds closed intervals. An interval of `b` that cuts an interval of `a`
leaves the shared endpoints in the result: [1, 5] minus [2, 3] is [1, 2] and [3, 5]. An
interval of `a` that is inside an interval of `b`, endpoints included, is removed
whole. An interval of `b` of one point removes nothing from a longer interval of `a`.

See also [`wnunid`](@ref), which has an example, and [`wncomd`](@ref).

# References

- [NAIF documentation of `wndifd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wndifd_c.html)
"""
function wndifd(a::Window, b::Window)
    A, B = a.data, b.data
    acard, bcard = length(A), length(B)
    bcard == 0 && return copy(a)
    c = Float64[]
    apb = 1
    bpb = 1
    while apb + 1 <= acard  # invariant: c is the difference for a's intervals before apb
        f = A[apb]
        l = A[apb + 1]
        unrslv = bpb + 1 <= bcard
        keep = true
        while unrslv
            bl = B[bpb]
            br = B[bpb + 1]
            if l < bl
                unrslv = false
            elseif f > br
                bpb += 2
                unrslv = bpb + 1 <= bcard
            elseif bl <= f && l <= br
                keep = false
                unrslv = false
            elseif bl <= f
                f = br
                bpb += 2
                unrslv = bpb + 1 <= bcard
            elseif f <= bl && l >= br && bl < br
                push!(c, f, bl)
                f = br
                if f == l
                    keep = false
                    unrslv = false
                end
                bpb += 2
                unrslv = unrslv && bpb + 1 <= bcard
            elseif f <= bl && l >= br && bl == br
                bpb += 2
                unrslv = bpb + 1 <= bcard
            else
                l = bl
                unrslv = false
            end
        end
        keep && push!(c, f, l)
        apb += 2
    end
    return _window_of(c)
end

"""
    wncomd(window, left, right) -> Window

Return the complement of `window` with respect to the interval [`left`, `right`], as
`wncomd_c` of CSPICE.

The result holds the closed parts of the interval that `window` does not cover. The
window is the first argument; CSPICE has it after the interval.

Throws `SpiceError(:badendpoints)` if `left > right`.

See also [`wnunid`](@ref), which has an example, and [`wndifd`](@ref).

# References

- [NAIF documentation of `wncomd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wncomd_c.html)
"""
function wncomd(w::Window, left::Real, right::Real)
    l = Float64(left)
    r = Float64(right)
    l > r && throw(
        SpiceError(
            :badendpoints,
            "wncomd: left endpoint $l is greater than right endpoint $r"
        )
    )
    d = w.data
    card = length(d)
    result = Window()
    if card == 0 || d[1] >= r || d[card] <= l
        return wninsd!(result, l, r)
    end
    i = 2
    while i <= card && d[i] < l          # invariant: intervals before i end before l
        i += 2
    end
    i <= card && d[i - 1] > l && wninsd!(result, l, d[i - 1])
    while i < card && d[i + 1] < r         # invariant: gaps before interval i are in result
        wninsd!(result, d[i], d[i + 1])
        i += 2
    end
    i <= card && d[i] < r && wninsd!(result, d[i], r)
    return result
end

"""
    wnelmd(window, point) -> Bool

Return `true` if `point` is in an interval of `window`, endpoints included, as
`wnelmd_c` of CSPICE. The window is the first argument; CSPICE has it last.

See also [`wnincd`](@ref).

# References

- [NAIF documentation of `wnelmd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnelmd_c.html)
"""
function wnelmd(w::Window, point::Real)
    d = w.data
    p = Float64(point)          # a double of `wnelmd_c`, as the stored end points
    for i in 1:2:(length(d) - 1)
        d[i] <= p <= d[i + 1] && return true
    end
    return false
end

"""
    wnincd(window, left, right) -> Bool

Return `true` if the interval [`left`, `right`] is inside one interval of `window`,
endpoints included, as
`wnincd_c` of CSPICE. The window is the first argument; CSPICE
has it last.

See also [`wnelmd`](@ref).

# References

- [NAIF documentation of `wnincd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnincd_c.html)
"""
function wnincd(w::Window, left::Real, right::Real)
    d = w.data
    l, r = Float64(left), Float64(right)     # doubles of `wnincd_c`, as the stored end points
    for i in 1:2:(length(d) - 1)
        (l >= d[i] && r <= d[i + 1]) && return true
    end
    return false
end

"""
    wnfetd(window, n) -> (left, right)

Return the endpoints of interval number `n` of `window`, as
`wnfetd_c` of CSPICE. `n` is 1-based; `wnfetd_c` takes a 0-based index.

Throws `SpiceError(:nointerval)` if `n` is not in `1:wncard(window)`.

# Examples
```jldoctest
julia> wnfetd(Window([1, 3, 7, 11]), 2)
(7.0, 11.0)
```

See also [`wncard`](@ref).

# References

- [NAIF documentation of `wnfetd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnfetd_c.html)
"""
function wnfetd(w::Window, n::Integer)
    (1 <= n <= wncard(w)) || throw(
        SpiceError(
            :nointerval,
            "wnfetd: interval $n is not in a window of $(wncard(w)) interval(s)"
        )
    )
    return w.data[2n - 1], w.data[2n]
end

"""
    wnsumd(window) -> (meas, avg, stddev, idxsml, idxlon)

Return a summary of `window`, as
`wnsumd_c` of CSPICE.

- `meas`: the sum of the lengths of the intervals.
- `avg`, `stddev`: the mean and the standard deviation of the lengths.
- `idxsml`, `idxlon`: the index in `window` of the left endpoint of the shortest and of
  the longest interval; the first one if several are equal. The interval number is
  `(idx + 1) ÷ 2`.

The indexes are 1-based; those of `wnsumd_c` are 0-based. An empty window gives 0 for all
five values.

!!! warning "Difference from CSPICE"
    Where rounding makes the variance of the lengths negative, as for intervals of
    equal length, `stddev` is 0. `wnsumd_c` of CSPICE N0067 gives NaN there.

# Examples
```jldoctest
julia> wnsumd(Window([1, 3, 7, 11]))
(6.0, 3.0, 1.0, 1, 3)
```

See also [`wncard`](@ref), [`wnfetd`](@ref).

# References

- [NAIF documentation of `wnsumd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnsumd_c.html)
"""
function wnsumd(w::Window)
    d = w.data
    card = length(d)
    card == 0 && return (0.0, 0.0, 0.0, 0, 0)
    sum = 0.0
    sumsqr = 0.0
    idxsml = 1
    idxlon = 1
    mshort = d[2] - d[1]
    mlong = mshort
    for i in 1:2:card  # invariant: sums and extremes cover intervals before i
        m = d[i + 1] - d[i]
        sum += m
        sumsqr += m * m
        if m < mshort
            idxsml = i
            mshort = m
        end
        if m > mlong
            idxlon = i
            mlong = m
        end
    end
    avg = sum * 2.0 / card
    # Rounding can make the variance of equal intervals slightly negative; C gives NaN
    # there.
    stddev = sqrt(max(sumsqr * 2.0 / card - avg * avg, 0.0))
    return (sum, avg, stddev, idxsml, idxlon)
end

# --- changes of a window in place, and the comparison of two windows ------------------

"""
    _wn_merge!(d, card, gap) -> d

The merge loop of `wnfild_`: the intervals in `d[1:card]` (`card > 0`, in order) that
are separated by a gap of at most `gap` are merged, and `d` is resized to the result.
With `gap = 0` it merges the intervals that overlap or touch (`d[j] + 0.0 == d[j]`).
"""
function _wn_merge!(d::Vector{Float64}, card::Int, gap::Float64)
    i = 2
    j = 2
    while j < card  # invariant: d[1:i-1] is final; j is the next right endpoint
        if d[j] + gap < d[j + 1]
            d[i] = d[j]
            d[i + 1] = d[j + 1]
            i += 2
        end
        j += 2
    end
    d[i] = d[j]
    resize!(d, i)
    return d
end

"""
    wnexpd!(window, left, right) -> window

Expand each interval of `window` and return `window`, as
`wnexpd_c` of CSPICE.

`left` is subtracted from each left endpoint and `right` is added to each right
endpoint. A negative value contracts the interval. An interval whose left endpoint then
exceeds its right endpoint is removed. Intervals that overlap or touch after the change
are merged. The window is the first argument; CSPICE has it last.

# Examples
```jldoctest
julia> wnexpd!(Window([1, 3, 7, 11, 20, 21]), 2, 1) == Window([-1, 4, 5, 12, 18, 22])
true

julia> wnexpd!(Window([1, 3, 7, 11]), -1.5, -1.5) == Window([8.5, 9.5])
true
```

See also [`wncond!`](@ref), [`wnfild!`](@ref).

# References

- [NAIF documentation of `wnexpd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnexpd_c.html)
"""
function wnexpd!(w::Window, left::Real, right::Real)
    l = Float64(left)
    r = Float64(right)
    d = w.data
    card = length(d)
    gone = 0
    for i in 1:2:card                    # invariant: d[1:i-1-gone] holds the kept intervals
        d[i - gone] = d[i] - l
        d[i - gone + 1] = d[i + 1] + r
        d[i - gone] > d[i - gone + 1] && (gone += 2)
    end
    card -= gone
    if card == 0
        empty!(d)
        return w
    end
    # The intervals were all moved by the same amounts, so they are still in order and
    # only neighbors can overlap.
    _wn_merge!(d, card, 0.0)
    return w
end

"""
    wncond!(window, left, right) -> window

Contract each interval of `window` and return `window`, as
`wncond_c` of CSPICE.

`left` is added to each left endpoint and `right` is subtracted from each right
endpoint; this is [`wnexpd!`](@ref) with `-left` and `-right`. An interval whose left
endpoint then exceeds its right endpoint is removed, and an interval of one point
remains. The window is the first argument; CSPICE has it last.

# Examples
```jldoctest
julia> wncond!(Window([1, 3, 7, 11, 20, 21]), 1, 1) == Window([2, 2, 8, 10])
true
```

# References

- [NAIF documentation of `wncond_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wncond_c.html)
"""
wncond!(w::Window, left::Real, right::Real) = wnexpd!(w, -Float64(left), -Float64(right))

"""
    wnextd!(window, side) -> window

Replace each interval of `window` by the interval of one point at its left
(`side = 'L'`) or right (`side = 'R'`) endpoint, and return `window`, as
`wnextd_c`
of CSPICE.

Letter case of `side` is ignored. The window is the first argument; CSPICE has it last.

Throws `SpiceError(:invalidendpntspec)` if `side` is not `'L'`, `'l'`, `'R'` or `'r'`;
the window is then unchanged.

# Examples
```jldoctest
julia> wnextd!(Window([1, 3, 7, 11]), 'R') == Window([3, 3, 11, 11])
true
```

# References

- [NAIF documentation of `wnextd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnextd_c.html)
"""
function wnextd!(w::Window, side::AbstractChar)
    d = w.data
    if side == 'L' || side == 'l'
        for i in 1:2:length(d)
            d[i + 1] = d[i]
        end
    elseif side == 'R' || side == 'r'
        for i in 1:2:length(d)
            d[i] = d[i + 1]
        end
    else
        throw(SpiceError(:invalidendpntspec, "wnextd!: side was '$side'; it must be 'L' or 'R'"))
    end
    return w
end

"""
    wnfild!(window, smlgap) -> window

Fill each gap of `window` that is not longer than `smlgap` and return `window`, as
`wnfild_c` of CSPICE.

The two intervals on each side of such a gap are merged. A gap is the distance between
the right endpoint of an interval and the left endpoint of the next one. The window is
the first argument; CSPICE has it last.

# Examples
```jldoctest
julia> wnfild!(Window([1, 3, 4, 6, 9, 11]), 1) == Window([1, 6, 9, 11])
true
```

See also [`wnfltd!`](@ref), [`wnexpd!`](@ref).

# References

- [NAIF documentation of `wnfild_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnfild_c.html)
"""
function wnfild!(w::Window, smlgap::Real)
    gap = Float64(smlgap)
    d = w.data
    card = length(d)
    card == 0 && return w
    _wn_merge!(d, card, gap)
    return w
end

"""
    wnfltd!(window, smlint) -> window

Remove each interval of `window` that is not longer than `smlint` and return `window`,
as
`wnfltd_c` of CSPICE.

An interval stays only if its length is greater than `smlint`, so `smlint = 0` removes
the intervals of one point. The window is the first argument; CSPICE has it last.

# Examples
```jldoctest
julia> wnfltd!(Window([1, 3, 4, 4, 9, 11.5]), 2) == Window([9, 11.5])
true
```

See also [`wnfild!`](@ref).

# References

- [NAIF documentation of `wnfltd_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnfltd_c.html)
"""
function wnfltd!(w::Window, smlint::Real)
    small = Float64(smlint)
    d = w.data
    card = length(d)
    i = 0
    for j in 2:2:card  # invariant: d[1:i] holds the kept intervals before j-1
        if d[j] - d[j - 1] > small
            i += 2
            d[i - 1] = d[j - 1]
            d[i] = d[j]
        end
    end
    resize!(d, i)
    return w
end

"""
    wnreld(a, op, b) -> Bool

Return `true` if the relation `a op b` holds between the windows `a` and `b`, as
`wnreld_c` of CSPICE.

| `op` | Relation |
|:-----|:---------|
| `"="` | `a` and `b` hold the same intervals |
| `"<>"` | `a` and `b` differ |
| `"<="` | each interval of `a` is inside an interval of `b` |
| `"<"` | as `"<="`, and `a` and `b` differ |
| `">="`, `">"` | as `"<="` and `"<"` with `a` and `b` exchanged |

Trailing blanks of `op` are ignored; leading blanks are not, as in CSPICE.

Throws `SpiceError(:emptystring)` if `op` is empty and `SpiceError(:invalidoperation)`
if it is not one of the above.

# Examples
```jldoctest
julia> a = Window([1, 3, 7, 11]); b = Window([0, 4, 6, 12]);

julia> wnreld(a, "<", b), wnreld(a, "=", b), wnreld(a, ">=", b)
(true, false, false)
```

See also [`wnincd`](@ref).

# References

- [NAIF documentation of `wnreld_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/wnreld_c.html)
"""
function wnreld(a::Window, op::AbstractString, b::Window)
    _chkfstr("wnreld", "relational operator", op)
    o = rstrip(op, ' ')
    equal = a.data == b.data
    o == "=" && return equal
    o == "<>" && return !equal
    if o in ("<=", "<", ">=", ">")
        inner, outer = o[1] == '<' ? (a, b) : (b, a)
        d = inner.data
        sub = all(i -> wnincd(outer, d[i], d[i + 1]), 1:2:length(d))
        return length(o) == 2 ? sub : sub && !equal
    end
    throw(
        SpiceError(
            :invalidoperation, "wnreld: the relational operator '$op' is not " *
                "recognized; it must be one of =, <>, <=, <, >=, >"
        )
    )
end
