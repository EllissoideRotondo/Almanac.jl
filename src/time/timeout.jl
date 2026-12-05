# ET to time strings: ports of `dpstr.c`, `zzvstrng.c`, `dpstrf.c` and `dpfmt.c` (the
# number formats of CSPICE, with their two-step rounding), `scanit.c` (the picture
# scanner), `timout.c`, `et2utc.c` and `etcal.c`.

# --- Numbers to strings ---

const _POW10 = (
    1.0, 10.0, 100.0, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8, 1.0e9, 1.0e10, 1.0e11, 1.0e12, 1.0e13,
    1.0e14, 1.0e15, 1.0e16, 1.0e17,
)
const _IPOW10 = (
    1.0, 0.1, 0.01, 0.001, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 1.0e-8, 1.0e-9, 1.0e-10, 1.0e-11,
    1.0e-12, 1.0e-13, 1.0e-14, 1.0e-15, 1.0e-16, 1.0e-17,
)

"Return the first `maxsig` significant decimal digits of `x` (in a tuple of 14, the rest 0) and its decimal exponent, generated with the arithmetic of CSPICE `dpstr`. Zero gives digits 0 and exponent 0. Requires `x >= 0`, `1 <= maxsig <= 14`."
function _dpstr_digits(x::Float64, maxsig::Int = 14)
    x == 0.0 && return ntuple(_ -> 0, Val(14)), 0
    buf = ntuple(_ -> 0, Val(14))
    copy = x
    exp10 = log10(copy)
    if exp10 < 0.0
        expont = trunc(Int, exp10) - 1
        k = -expont
        while k > 16
            copy *= 1.0e16
            k -= 16
        end
        k != 0 && (copy *= _POW10[k + 1])
    else
        expont = trunc(Int, exp10)
        k = expont
        while k > 16
            copy *= 1.0e-16
            k -= 16
        end
        k != 0 && (copy *= _IPOW10[k + 1])
    end
    copy = (round(copy * _POW10[maxsig], RoundNearestTiesAway) + 0.125) * _IPOW10[maxsig]
    if copy >= 10.0
        copy *= 0.1
        expont += 1
    end
    # Loop invariant: digits 1..n-1 are final and `copy` holds the rest, scaled so
    # that digit n is its integer part.
    for n in 1:maxsig
        d = clamp(trunc(Int, copy), 0, 9)
        buf = Base.setindex(buf, d, n)
        copy = (copy - d) * 10.0
    end
    return buf, expont
end

"""
    _dpstr(x, sigdig) -> String

Return `x` in the exponent form of CSPICE `dpstr` with `clamp(sigdig, 1,
14)` significant digits: a blank or `-`, one digit, the decimal point, the other
digits, `E+` or `E-` and the exponent with two digits at least.
"""
function _dpstr(x::Float64, sigdig::Integer)::String
    maxsig = Int(clamp(sigdig, 1, 14))
    x == 0.0 && return string(" 0.", '0'^(maxsig - 1), "E+00")
    digits, expont = _dpstr_digits(abs(x), maxsig)
    io = IOBuffer()
    print(io, x < 0.0 ? '-' : ' ', digits[1], '.')
    for n in 2:maxsig
        print(io, digits[n])
    end
    print(io, expont >= 0 ? "E+" : "E-", lpad(abs(expont), 2, '0'))
    return String(take!(io))
end

"""
    _vsbstr(buf, digits, expont, from, to, fill=' ', rnd=true) -> (buf, carry)

Append to `buf` the characters of slots `from..to` of the virtual digit string of CSPICE
`zzvsbstr` (negative slots are integer digits, slot 0 is the decimal point, positive
slots are decimals), rounded at slot `to` if `rnd`, with `fill` in the integer slots to
the left of the number, and return the buffer and whether the rounding carried out of
slot `from`. `digits` and `expont` come from `_dpstr_digits(x, 14)`, and `from <= to`.
"""
@inline function _vsbstr(
        buf, digits::NTuple{14, Int}, expont::Int, from::Int, to::Int,
        fill::Char = ' ', rnd::Bool = true
    )
    index(slot) = slot < 0 ? expont + slot + 1 : expont + slot
    incr = false
    if rnd
        slot = to + 1 == 0 ? 1 : to + 1
        i = index(slot)
        incr = 0 <= i < 14 && digits[i + 1] >= 5
    end
    base = _blen(buf) - from + 1
    buf = _bresize(buf, _blen(buf) + to - from + 1)
    # Loop invariant: slots `slot+1..to` are written and `incr` is the carry into `slot`.
    for slot in to:-1:from
        c = if slot == 0
            UInt8('.')
        else
            i = index(slot)
            if i < 0
                if incr
                    incr = false
                    UInt8('1')
                else
                    slot < -1 ? UInt8(fill) : UInt8('0')
                end
            elseif i < 14
                v = digits[i + 1] + (incr ? 1 : 0)
                v == 10 ? UInt8('0') : (incr = false; UInt8('0') + UInt8(v))
            else
                incr = false
                UInt8('0')
            end
        end
        buf = _bset(buf, base + slot, c)
    end
    return buf, incr
end

"""
    _dpstrf(buf, x, sigdig) -> buf

Append to `buf` the number `x` in fixed-point form with `clamp(sigdig, 1,
14)` significant digits, as CSPICE `dpstrf(x, sigdig, 'F')` writes it: a blank or `-`
for the sign, then the digits; the rounding is the two-step rounding of CSPICE (to 14
digits, then to the requested digit), so a tie rounds away from zero.
"""
function _dpstrf(buf::_ByteBuf, x::Float64, sigdig::Integer)
    maxdig = Int(clamp(sigdig, 1, 14))
    buf = _bpush(buf, x < 0.0 ? UInt8('-') : UInt8(' '))
    if x == 0.0
        buf = _bpush(_bpush(buf, UInt8('0')), UInt8('.'))
        return _putn(buf, UInt8('0'), maxdig)
    end
    digits, expont = _dpstr_digits(abs(x))
    first = expont >= 0 ? -expont - 1 : -expont
    last = first + maxdig - 1
    first < 0 && last >= 0 && (last += 1)
    first = min(-1, first)
    s0 = _blen(buf)                      # the digits start at `s0 + 1`
    buf, carry = _vsbstr(buf, digits, expont, first, last)
    if carry
        buf = _bresize(buf, s0)
        first -= 1
        buf, _ = _vsbstr(buf, digits, expont, first, last)
        last > 0 && (buf = _bresize(buf, _blen(buf) - 1))
    end
    if last < 0
        buf = _bpush(_putn(buf, UInt8('0'), -1 - last), UInt8('.'))
    end
    # The blanks of the fill go: the digits follow the sign.
    return _bdelete(buf, s0 + 1, _skip_blanks(buf, s0 + 1) - 1)
end

"""
    _dpfmt!(buf, x, pictur) -> buf

Append to `buf` the number `x` written to the picture `pictur`, a number picture of
CSPICE `dpfmt` without blanks: an optional `+` or `-`, then one character for each
integer digit (a leading `0` asks for zero fill), and optionally a decimal point and one character for each
decimal. The number is rounded at the last decimal and written in exactly
`length(pictur)` characters: right justified, the minus sign next
to the first digit, the exponent form of `dpstr` when the integer part does not fit and
`*` characters when that does not fit either. `buf` is a `Vector{UInt8}` or a
`_StackBuf`, and `pictur` anything with `length` and indexing.
"""
@inline function _dpfmt!(buf, x::Float64, p)
    lastch = length(p)
    lastch == 0 && return buf
    sign = x > 0.0 ? UInt8('+') : (x < 0.0 ? UInt8('-') : UInt8(' '))
    sprsiz = x < 0.0 ? 1 : 0
    if p[1] == UInt8('+')
        needsn, sgnlen = true, 1
    elseif p[1] == UInt8('-')
        needsn, sgnlen = true, 1
        x > 0.0 && (sign = UInt8(' '))
    else
        x > 0.0 && (sign = UInt8(' '))
        needsn, sgnlen = false, sprsiz
    end
    start = needsn ? 2 : 1
    fill = start <= lastch && p[start] == UInt8('0') ? '0' : ' '
    dpat = 0
    for k in 1:lastch
        if p[k] == UInt8('.')
            dpat = k
            break
        end
    end
    intlen, declen = dpat > 0 ? (dpat - start, lastch - dpat) : (lastch - start + 1, -1)
    shift = false
    if start == 1 && sgnlen == 1
        intlen -= 1
        shift = true
        if intlen == -1
            intlen = 0
            declen -= 1
            declen == 0 && return _putn(buf, UInt8('*'), lastch)
        end
    end
    y = abs(x)
    digits, expont = _dpstr_digits(y)
    (expont >= intlen && y != 0.0) &&
        return _puts(buf, _dpfmt_exp(x, sign, sgnlen, lastch, expont))
    ((intlen == 0 && declen == 0) || -intlen > declen) && return _putn(buf, UInt8('*'), lastch)
    s0 = _blen(buf)
    sgnlen == 1 && (buf = _bpush(buf, sign))
    buf, carry = _vsbstr(buf, digits, expont, -intlen, declen, fill, true)
    if carry
        buf = _bresize(buf, s0)
        return _puts(buf, _dpfmt_exp(x, sign, sgnlen, lastch, expont))
    end
    if shift
        # The first character that is neither a blank nor the sign moves the sign next to
        # it.
        frstch = 0
        for k in (s0 + 1):_blen(buf)
            c = _bget(buf, k)
            if c != UInt8(' ') && c != UInt8('-')
                frstch = k - s0
                break
            end
        end
        if frstch > 2
            buf = _bset(buf, s0 + frstch - 1, _bget(buf, s0 + 1))
            buf = _bset(buf, s0 + 1, UInt8(' '))
        end
    end
    return _putn(buf, UInt8(' '), lastch - (_blen(buf) - s0))
end

"The exponent form of `_dpfmt!`, right justified in `lastch` characters (or `*`s); the rare path, which builds strings."
@noinline function _dpfmt_exp(x::Float64, sign::UInt8, sgnlen::Int, lastch::Int, expont::Int)::String
    sigdig = lastch - sgnlen - (min(1, div(expont, 1000)) + 4 + min(1, div(expont, 100))) - 1
    sigdig < 1 && return '*'^lastch
    e = _dpstr(x, sigdig)
    e = lstrip(string(Char(sign), SubString(e, 2)), ' ')
    return String(ncodeunits(e) >= lastch ? first(e, lastch) : lpad(e, lastch))
end

# --- TIMOUT ---

# Marks of a `timout` picture. The number of a mark is its slot in the `ID` array of
# `timout.c`; slot 1 is text that is not a mark.
const _TO_MARKS = (
    "YYYY" => 2, "YR" => 3, "MON" => 4, "Mon" => 5, "mon" => 6, "MONTH" => 7,
    "Month" => 8, "month" => 9, "MM" => 10, "DOY" => 11, "WKD" => 12, "Wkd" => 13, "wkd" => 14,
    "WEEKDAY" => 15, "Weekday" => 16, "weekday" => 17, "DD" => 18, "MN" => 19, "HR" => 20,
    "SC" => 21, ".#" => 22, "#" => 23, "JULIAND" => 24, "::UTC" => 25, "::TDB" => 26,
    "::TDT" => 27, "::TT" => 28, "SP2000" => 29, "SP1950" => 30, "::RND" => 31, "::TRNC" => 32,
    "ERA" => 33, "era" => 34, "?ERA?" => 35, "?era?" => 36, "AMPM" => 37, "ampm" => 38,
    "::UTC+" => 39, "::UTC-" => 40, "::JCAL" => 41, "::GCAL" => 42, "::MCAL" => 43, "AP" => 46,
)

"The marks in descending ASCII order: the order in which `scan` tries the marks that start with one character, so that the longest of `::UTC+`, `::UTC` or `MONTH`, `MON` wins."
const _TO_SCAN = sort!(collect(_TO_MARKS); by = first, rev = true)

const _ID_TEXT = 1
const _ID_HASH = 23
const _ID_UTC = 25
const _ID_TDB = 26
const _ID_TDT = 27
const _ID_TT = 28
const _ID_RND = 31
const _ID_UTCP = 39
const _ID_UTCM = 40
const _ID_JCAL = 41
const _ID_GCAL = 42
const _ID_MCAL = 43

# Classes of the marks (`CLASS` of `timout.c`); a component class is also the index of
# its value in `values`.
const _TC_TEXT = 2
const _TC_YEAR = 3
const _TC_YR = 4
const _TC_MM = 11
const _TC_DOY = 12
const _TC_DD = 19
const _TC_MN = 20
const _TC_HR = 21
const _TC_SC = 22
const _TC_POINT = 23
const _TC_PLACE = 24
const _TC_JD = 25
const _TC_SP2000 = 30
const _TC_SP1950 = 31
const _TC_SYSTEM = 45
const _TC_CAL = 46
const _TC_AP = 47
const _TC_MONTH = 48
const _TC_WKDAY = 49
const _TC_ERA = 50
const _TC_AMPM = 51
const _TC_SIGNED_YEAR = 52

"Return the class of the mark number `id` (`1:46`)."
function _to_class(id::Int)::Int
    id == 1 && return _TC_TEXT
    4 <= id <= 9 && return _TC_MONTH
    12 <= id <= 17 && return _TC_WKDAY
    (25 <= id <= 28 || id == 39 || id == 40) && return _TC_SYSTEM
    33 <= id <= 36 && return _TC_ERA
    (id == 37 || id == 38) && return _TC_AMPM
    41 <= id <= 43 && return _TC_CAL
    id == 46 && return _TC_AP
    return id + 1
end

"Return half of the unit of the component class `type` in seconds, the amount that `::RND` adds before truncation (`PAD` of `timout.c`); 0 for a class that is not a number."
function _to_pad(type::Int)::Float64
    type == _TC_SC && return 0.5
    type == _TC_MN && return 0.5 * 60.0
    (type == _TC_HR || type == _TC_AP) && return 0.5 * 60.0 * 60.0
    (type == _TC_DD || type == _TC_DOY || type == _TC_JD) && return 0.5 * 60.0 * 60.0 * 24.0
    type == _TC_MM && return 0.5 * 60.0 * 60.0 * 24.0 * 30.0
    (type == _TC_YEAR || type == _TC_YR) && return 0.5 * 60.0 * 60.0 * 24.0 * 365.0
    (type == _TC_SP2000 || type == _TC_SP1950) && return 0.5
    return 0.0
end

"Return the number picture of the numeric component class `type` and the width of that picture (`ORIGNL` and `LENGTH` of `timout.c`)."
function _to_format(type::Int)
    type == _TC_YEAR && return "YYYY", 4
    type == _TC_YR && return "0Y", 2
    type == _TC_DOY && return "0DD", 3
    type == _TC_DD && return "0D", 2
    type == _TC_MM && return "0M", 2
    (type == _TC_HR || type == _TC_AP) && return "0H", 2
    type == _TC_MN && return "0M", 2
    type == _TC_SC && return "0S", 2
    type == _TC_JD && return "XXXXXXX", 7
    return "XXXXXXXXXXX", 11
end

const _WEEKDAY_NAMES = (
    "Sunday", "Monday", "Tuesday", "Wednesday", "Thursday", "Friday",
    "Saturday",
)

# The longest picture that `timout` reads: 255 characters of up to four bytes, and the
# blank after them.
const _TO_MAXBYTES = 4 * 255 + 1

"""
    _to_scan!(ident, beg, fin, mystr) -> ntokns

Write the tokens of the picture `mystr` in order and return their number: for each
token the number of its mark (`_ID_TEXT` for a run of characters that start no mark)
and its first and last position (`scan` with the marks of `timout`). At each position
the marks are tried in descending ASCII order.
"""
@inline function _to_scan!(ident, beg, fin, mystr)
    n = length(mystr)
    ntokns = 0
    known = true
    start = 1
    # Loop invariant: `mystr[1:start-1]` is covered by the `ntokns` tokens, and `known`
    # says whether the last token is a mark.
    while start <= n
        hit = 0
        stop = start
        c = mystr[start]
        for (mark, id) in _TO_SCAN
            m = codeunits(mark)
            m[1] == c || continue
            stop = start + length(m) - 1
            if stop <= n && _matches(mystr, start, m)
                hit = id
                break
            end
        end
        if hit != 0
            ntokns += 1
            ident[ntokns], beg[ntokns], fin[ntokns] = hit, start, stop
            known = true
            start = stop + 1
        else
            if known
                ntokns += 1
                ident[ntokns], beg[ntokns], fin[ntokns] = _ID_TEXT, start, start
                known = false
            else
                fin[ntokns] = start
            end
            start += 1
        end
    end
    return ntokns
end

"The class of token `i` of the `n` tokens `ident`; `_TC_TEXT` after the last."
@inline _to_tclass(ident, n::Int, i::Int) = i <= n ? _to_class(ident[i]) : _TC_TEXT

"""
    _to_put!(out, appnd, text, hw) -> hw

Write `text` at `appnd` of the line `out` of 256 bytes, and blank the rest of the
line, as the Fortran assignment does. The bytes of `out` after `hw` are blank, so the
blanks are written up to `hw` only; the result is the new bound.
"""
@inline function _to_put!(out, appnd::Int, text, hw::Int)
    appnd <= 256 || return hw
    t = text isa AbstractString ? codeunits(text) : text
    last = min(256, appnd + length(t) - 1)
    for i in appnd:last
        out[i] = t[i - appnd + 1]
    end
    for i in (last + 1):hw
        out[i] = _BLANK
    end
    return max(last, appnd - 1)
end

@noinline _timout_nonfinite(x) = throw(
    SpiceError(:valueoutofrange, "timout: the epoch $x or a component of it is not finite")
)

"""
    timout([ctx,] et, pictur) -> String

Return the epoch `et` (seconds past J2000 TDB) as a string in the form of the picture
`pictur`, as
`timout_c`.

The constants of a leap-second kernel must be loaded (`DELTET/DELTA_T_A`, `DELTET/K`,
`DELTET/EB` and `DELTET/M`); the table of leap seconds is needed only for a UTC epoch
or a calendar component. The picture is copied to the result with each
mark replaced by its component. Marks are case sensitive:

| Mark                                  | Component                                             |
|:--------------------------------------|:------------------------------------------------------|
| `YYYY`, `YR`                          | year; last two digits of the year                     |
| `MM`                                  | month number                                          |
| `MON`, `Mon`, `mon`                   | month name, three letters, in that letter case        |
| `MONTH`, `Month`, `month`             | month name, in that letter case                       |
| `DD`, `DOY`                           | day of the month; day of the year                     |
| `WKD`, `Wkd`, `wkd`                   | weekday, three letters                                |
| `WEEKDAY`, `Weekday`, `weekday`       | weekday                                               |
| `HR`, `AP`                            | hour 0 to 23; hour 1 to 12                            |
| `MN`, `SC`                            | minute; second                                        |
| `AMPM`, `ampm`                        | `A.M.` or `P.M.`, in that letter case                 |
| `ERA`, `era`                          | `B.C.` or `A.D.`                                      |
| `?ERA?`, `?era?`                      | the era, blank for years from 1000 on, A.D. or B.C.   |
| `JULIAND`                             | Julian date                                           |
| `SP2000`, `SP1950`                    | seconds past J2000; seconds past J1950                |
| `.#`, `#`                             | decimal point and decimals of the component to the left |

These marks write nothing and select how the components are computed:

| Mark                                  | Selects                                               |
|:--------------------------------------|:------------------------------------------------------|
| `::UTC`, `::TDB`, `::TDT`, `::TT`     | time system                                           |
| `::UTC+h[:mm]`, `::UTC-h[:mm]`        | time zone, such as `::UTC-8` or `::UTC+5:30`          |
| `::GCAL`, `::JCAL`, `::MCAL`          | Gregorian, Julian or mixed calendar                   |
| `::RND`, `::TRNC`                     | round or truncate the last component (default: truncate) |

A picture without a system or zone mark is UTC, and one without a calendar mark is
Gregorian, unless [`timdef`](@ref) changed the default of the context. The result has
no trailing blanks. [`tpictr`](@ref) makes a picture from a sample string.

CSPICE counts days in 32-bit integers. For `abs(et)` above about 1.855e14 s (about
±5.8 million years), every component, `JULIAND`, `SP2000` and `SP1950` included, is
that of a wrapped day number, as in CSPICE.

Throws `SpiceError`:
- `:emptystring` if `pictur` is the empty string;
- `:missingtimeinfo` if the constants of a leap-second kernel are not loaded;
- `:noleapseconds` if the picture needs the table of leap seconds and it is not loaded;
- `:valueoutofrange` if `et` is infinite or NaN;
- `:valueoutofrange` if `et = ±floatmax()` and the picture writes an hour, a minute, a
  second, `JULIAND`, `SP2000` or `SP1950`. These components overflow there.

!!! warning "Difference from CSPICE"
    For an infinite or NaN `et`, CSPICE returns the string of an arbitrary epoch, such
    as `1971` for the picture `YYYY`. For a component that overflows, it writes 0.
    Almanac throws `SpiceError(:valueoutofrange)` in both cases.

# Examples
```julia
furnsh("naif0012.tls")
et = str2et("2025-03-01T12:34:56.789")
timout(et, "YYYY-MM-DDTHR:MN:SC.### ::UTC")       # ISO form, UTC, truncated
timout(et, "Mon DD, YYYY AP:MN ampm ::UTC-8")     # 12 hour clock in a time zone
timout(et, "JULIAND.##### ::TDB ::RND")           # Julian date in TDB, rounded
```

See also [`et2utc`](@ref), [`etcal`](@ref), [`str2et`](@ref).

# References

- [NAIF documentation of `timout_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/timout_c.html)
"""
function timout(
        ks::KernelSet, et::Real, pictur::AbstractString,
        defs::TimeDefaults = TimeDefaults()
    )::String
    isempty(pictur) && throw(
        SpiceError(
            :emptystring, "timout: the picture is an empty " *
                "string (a blank picture gives a blank string)"
        )
    )
    l = _lsk_constants(ks, :missingtimeinfo)
    isfinite(primal(et)) || _timout_nonfinite(primal(et))
    # The picture, left justified, with one blank after it: the blank closes the last
    # numeric component.
    # The buffers are on the stack: every function that takes one is inlined.
    pic = strip(pictur, ' ')
    nb = length(pic) <= 255 ? ncodeunits(pic) : nextind(pic, 0, 256) - 1
    buf = _StackVec{_TO_MAXBYTES, UInt8}(undef)
    cu = codeunits(pic)
    for k in 1:nb
        buf[k] = cu[k]
    end
    buf[nb + 1] = _BLANK
    mystr = _Span(buf, 1, nb + 1)
    ident = _StackVec{_TO_MAXBYTES, Int}(undef)
    beg = _StackVec{_TO_MAXBYTES, Int}(undef)
    fin = _StackVec{_TO_MAXBYTES, Int}(undef)
    ntokns = _to_scan!(ident, beg, fin, mystr)

    # Time system: the default, or the first system mark of the picture.
    hoff = moff = 0.0
    dozone = false
    tsys = defs.system
    timtyp = _ID_UTC
    if tsys == "TDB"
        timtyp = _ID_TDB
    elseif tsys == "TDT" || tsys == "TT"
        timtyp = _ID_TDT
    elseif tsys != "UTC"
        hoff, moff, ok = _zone_offsets(defs.zone)
        dozone = ok
        timtyp = ok ? _ID_UTCP : _ID_UTC
    end
    i = 1
    unknwn = true
    while unknwn && i <= ntokns
        if _to_class(ident[i]) == _TC_SYSTEM
            timtyp = ident[i]
            unknwn = false
            dozone = false
            if ident[i] == _ID_UTCP || ident[i] == _ID_UTCM
                hoff, moff, last, ok = _zzutcpm(mystr, beg[i])
                if ok
                    # The digits of the offset belong to the mark, not to the text.
                    dozone = true
                    timtyp = _ID_UTCP
                    if i < ntokns && last == fin[i + 1]
                        ident[i + 1] = ident[i]
                        i += 1
                    else
                        fin[i] = last
                        i < ntokns && (beg[i + 1] = last + 1)
                    end
                end
            end
        end
        i += 1
    end

    # Calendar: the default, or the first calendar mark of the picture.
    caltyp = defs.calendar == "GREGORIAN" ? _ID_GCAL :
        (defs.calendar == "JULIAN" ? _ID_JCAL : _ID_MCAL)
    pumpup = false
    doera = false
    calfound = false
    for k in 1:ntokns
        id = ident[k]
        if !calfound && _to_class(id) == _TC_CAL
            caltyp = id
            calfound = true
        end
        pumpup |= id == _ID_RND
        doera |= 33 <= id <= 36
    end
    vanish = false

    # Remove the marks that write nothing.
    nall = ntokns
    ntokns = 0
    # Loop invariant: the kept tokens of `1:k-1` are at `1:ntokns`.
    for k in 1:nall
        id = ident[k]
        (_to_class(id) == _TC_SYSTEM || _to_class(id) == _TC_CAL || id == _ID_RND || id == 32) &&
            continue
        ntokns += 1
        ident[ntokns], beg[ntokns], fin[ntokns] = id, beg[k], fin[k]
    end

    # With `::RND`, add half of the smallest unit that the picture shows.
    timpad = 0.0
    if pumpup
        i = 1
        while i <= ntokns
            type = _to_tclass(ident, ntokns, i)
            if type == _TC_TEXT || type == _TC_POINT || type == _TC_PLACE || type == _TC_AMPM ||
                    type == _TC_ERA || type == _TC_MONTH || type == _TC_WKDAY
                i += 1
            else
                factor = 1.0
                incr = _to_pad(type)
                i += 1
                if _to_tclass(ident, ntokns, i) == _TC_POINT
                    factor *= 0.1
                    i += 1
                    while i <= ntokns && ident[i] == _ID_HASH
                        factor *= 0.1
                        i += 1
                    end
                end
                incr *= factor
                timpad = timpad != 0.0 ? min(timpad, incr) : incr
            end
        end
    end

    values = _StackVec{52, Float64}(0.0)
    have = _StackVec{52, Bool}(false)
    myet = primal(et)
    sp1950 = _SPD * (j2000() - j1950())
    if timtyp == _ID_TDB
        myet += timpad
        values[_TC_SP2000] = myet
        values[_TC_JD] = _unitim(l, myet, _US_TDB, _US_JDTDB)
        bastyp, ymdfmt, ywfmt = _TT_FORMAL, _TT_YMDF, _TT_YMWDF
    elseif timtyp == _ID_TDT || timtyp == _ID_TT
        myet = _unitim(l, myet, _US_TDB, _US_TDT) + timpad
        values[_TC_SP2000] = myet
        values[_TC_JD] = _unitim(l, myet, _US_TDT, _US_JDTDT)
        bastyp, ymdfmt, ywfmt = _TT_FORMAL, _TT_YMDF, _TT_YMWDF
    else
        myet = _unitim(l, myet, _US_TDB, _US_TDT) + timpad
        bastyp, ymdfmt, ywfmt = _TT_TDT, _TT_YMD, _TT_YMWD
    end
    if bastyp == _TT_FORMAL
        values[_TC_SP1950] = values[_TC_SP2000] + sp1950
        have[_TC_SP2000] = have[_TC_SP1950] = have[_TC_JD] = true
    end

    out = _StackVec{256, UInt8}(_BLANK)
    hw = 0                        # the bytes of `out` after `hw` are blank
    appnd = 1
    making = false
    go2jul = false
    fmt = _StackBuf{_TO_MAXBYTES}()   # the number picture of the component being made
    num = _StackBuf{_TO_MAXBYTES}()   # the component, written to its picture
    width = 0
    numtyp = _TC_YEAR
    timfmt = 1
    intyp = ymdfmt
    value = 0.0
    ptvec = zero(SVector{7, Float64})
    ntvec = zero(SVector{7, Float64})

    # Loop invariant: tokens `1:i-1` are written to `out[1:appnd-1]`, except a numeric
    # component that is still collecting its decimals (`making`, with picture `fmt`).
    for i in 1:ntokns
        type = _to_tclass(ident, ntokns, i)
        len = fin[i] - beg[i] + 1
        text = _Span(buf, beg[i], len)
        if type != _TC_PLACE && making && (type != _TC_POINT || have[_TC_POINT])
            # The component is complete: truncate it to its decimals and write it. The
            # value is moved one eighth of the last place below the cut so that the
            # rounding of `dpfmt` gives the truncated digits.
            # At et = ±floatmax() the arithmetic of CSPICE overflows to NaN.
            isfinite(value) || _timout_nonfinite(primal(et))
            trncat = clamp(width - _to_format(numtyp)[2] - 1, 0, 14)
            frac = value - trunc(value)
            if frac < 0.0
                value -= 1.0
                frac += 1.0
            end
            intmed = (trunc(frac * _POW10[trncat + 1]) - 0.125) / _POW10[trncat + 1]
            value = trunc(value) + clamp(intmed, 0.0, 1.0)
            hw = _to_put!(out, appnd, _dpfmt!(_bresize(num, 0), value, fmt), hw)
            appnd += width
            have[_TC_POINT] = false
            making = false
        end
        if type == _TC_TEXT
            hw = _to_put!(out, appnd, text, hw)
            appnd += len
        elseif type == _TC_PLACE
            if making
                _puts(fmt, text)
                width += len
            else
                if appnd <= 256
                    out[appnd] = text[1]
                    hw = max(hw, appnd)
                end
                appnd += len
            end
        elseif type == _TC_POINT
            if !making
                hw = _to_put!(out, appnd, text, hw)
                appnd += len
                have[_TC_POINT] = false
            else
                _puts(fmt, text)
                width += len
                have[_TC_POINT] = true
                if timfmt != 2
                    # Fraction of the unit: where the epoch lies between the start of
                    # this unit and the start of the next one.
                    pt = _ttrans(_lsk_table(ks, :noleapseconds), intyp, bastyp, Tuple(ptvec), Val(true))
                    nt = _ttrans(_lsk_table(ks, :noleapseconds), intyp, bastyp, Tuple(ntvec), Val(true))
                    delta = max(1.0, nt[1] - pt[1])
                    value += clamp((myet - pt[1]) / delta, 0.0, 1.0)
                end
            end
        else
            making = true
            have[_TC_POINT] = false
            f, width = _to_format(type)
            _puts(_bresize(fmt, 0), f)
            numtyp = type
            if !have[type]
                if type == _TC_WKDAY
                    tv = _ttrans(_lsk_table(ks, :noleapseconds), bastyp, ywfmt, _tvec(myet), Val(true))
                    if timtyp == _ID_UTCP
                        tv = _ttrans(
                            _lsk_table(ks, :noleapseconds), _TT_YMWDF, _TT_YMWDF,
                            (tv[1], tv[2], tv[3], tv[4], tv[5] + hoff, tv[6] + moff, 0.0),
                            Val(true),
                        )
                    end
                    values[_TC_WKDAY] = tv[4]
                    have[_TC_WKDAY] = true
                elseif type == _TC_SP2000 || type == _TC_SP1950
                    values[_TC_SP2000] = _ttrans(_lsk_table(ks, :noleapseconds), bastyp, _TT_FORMAL, _tvec(myet), Val(true))[1]
                    values[_TC_SP1950] = values[_TC_SP2000] + sp1950
                    have[_TC_SP2000] = have[_TC_SP1950] = true
                elseif type == _TC_JD
                    values[_TC_JD] = _ttrans(_lsk_table(ks, :noleapseconds), bastyp, _TT_JDUTC, _tvec(myet), Val(true))[1]
                    have[_TC_JD] = true
                else
                    tv = _ttrans(_lsk_table(ks, :noleapseconds), bastyp, ymdfmt, _tvec(myet), Val(true))
                    values[_TC_SC] = tv[6]
                    if timtyp == _ID_UTCP
                        tv = _ttrans(
                            _lsk_table(ks, :noleapseconds), _TT_YMDF, _TT_YMDF,
                            (tv[1], tv[2], tv[3], tv[4] + hoff, tv[5] + moff, 0.0, tv[7]),
                            Val(true),
                        )
                    end
                    values[_TC_HR] = tv[4]
                    values[_TC_MN] = tv[5]
                    values[_TC_AP] = tv[4] == 0.0 ? 12.0 : (tv[4] > 12.0 ? tv[4] - 12.0 : tv[4])
                    jyear, jmonth, jday, jdoy = gr2jul(_nint(tv[1]), _nint(tv[2]), _nint(tv[3]))
                    gyear, gmonth, gday, gdoy = jul2gr(jyear, jmonth, jday)
                    if caltyp == _ID_GCAL
                        go2jul = false
                    elseif caltyp == _ID_JCAL
                        go2jul = true
                    else
                        go2jul = gyear < 1582 || (
                            gyear == 1582 &&
                                (gmonth < 10 || (gmonth == 10 && gday < 15))
                        )
                    end
                    cy, cm, cd, cdoy = go2jul ? (jyear, jmonth, jday, jdoy) :
                        (gyear, gmonth, gday, gdoy)
                    values[_TC_YEAR] = Float64(cy)
                    values[_TC_MM] = Float64(cm)
                    values[_TC_DD] = Float64(cd)
                    values[_TC_DOY] = Float64(cdoy)
                    values[_TC_SIGNED_YEAR] = values[_TC_YEAR]
                    if doera
                        if values[_TC_YEAR] < 1.0
                            values[_TC_YEAR] = 1.0 - values[_TC_YEAR]
                            values[_TC_ERA] = 1.0
                        else
                            values[_TC_ERA] = 2.0
                        end
                        vanish = values[_TC_YEAR] >= 1000.0
                    end
                    values[_TC_YR] = _rmaind(values[_TC_YEAR], 100.0)[2]
                    for t in (
                            _TC_YEAR, _TC_YR, _TC_DOY, _TC_MM, _TC_MONTH, _TC_DD, _TC_HR,
                            _TC_MN, _TC_SC, _TC_AP, _TC_ERA,
                        )
                        have[t] = true
                    end
                end
            end
            if type == _TC_MONTH || type == _TC_WKDAY
                name = type == _TC_MONTH ? _MONTH_NAMES[clamp(_nint(values[_TC_MM]), 1, 12)] :
                    _WEEKDAY_NAMES[clamp(_nint(values[_TC_WKDAY]), 1, 7)]
                # 0..5, as the marks are listed
                style = (ident[i] - (type == _TC_MONTH ? 4 : 12))
                nc = style < 3 ? 3 : ncodeunits(name)
                # The name in the letter case of the mark: upper, as listed, or lower.
                _bresize(num, 0)
                for k in 1:nc
                    c = codeunit(name, k)
                    _bpush(num, style % 3 == 0 ? _upper(c) : (style % 3 == 2 ? _lower(c) : c))
                end
                hw = _to_put!(out, appnd, num, hw)
                appnd += nc
                making = false
            elseif type == _TC_ERA
                upper = ident[i] == 33 || ident[i] == 35
                ad = values[_TC_ERA] == 2.0
                hw = _to_put!(out, appnd, ad ? (upper ? " A.D." : " a.d.") : (upper ? " B.C." : " b.c."), hw)
                if ident[i] >= 35
                    if vanish
                        hw = _to_put!(out, appnd, " ", hw)
                        appnd += 1
                    else
                        appnd += 6
                    end
                else
                    # The era moves to `appnd`, without the blanks before it.
                    hw = _to_lstrip!(out, appnd, hw)
                    appnd += 4
                end
                making = false
            elseif type == _TC_AMPM
                pm = values[_TC_HR] >= 12.0
                hw = _to_put!(out, appnd, ident[i] == 37 ? (pm ? "P.M." : "A.M.") : (pm ? "p.m." : "a.m."), hw)
                appnd += 4
                making = false
            else
                value = values[type]
            end
            if making
                # The time vectors of the start of this unit and of the next one, for
                # the fraction that a `.#` may ask for.
                ptvec = zero(SVector{7, Float64})
                ntvec = zero(SVector{7, Float64})
                incr = 1.0
                timfmt = 1
                intyp = ymdfmt
                if type == _TC_YEAR || type == _TC_YR
                    stopat = 1
                elseif type == _TC_MM
                    stopat = 2
                elseif type == _TC_DD || type == _TC_DOY
                    stopat = 3
                elseif type == _TC_HR || type == _TC_AP
                    stopat = 4
                elseif type == _TC_MN
                    stopat = 5
                elseif type == _TC_SC
                    stopat = 6
                    incr = 0.0
                else
                    stopat = 1
                    timfmt = 2
                    incr = 0.0
                    intyp = type != _TC_JD ? bastyp :
                        (
                            (timtyp == _ID_TDT || timtyp == _ID_TT) ? _TT_JDTDT :
                            (timtyp == _ID_TDB ? _TT_JDTDB : _TT_JDUTC)
                        )
                end
                if timfmt == 1
                    comps = (_TC_SIGNED_YEAR, _TC_MM, _TC_DD, _TC_HR, _TC_MN, _TC_SC)
                    for j in 1:stopat
                        ptvec = Base.setindex(ptvec, values[comps[j]], j)
                    end
                else
                    ptvec = Base.setindex(ptvec, values[type], 1)
                end
                ntvec = Base.setindex(ptvec, ptvec[stopat] + incr, stopat)
                if type == _TC_YEAR || type == _TC_YR
                    ptvec = Base.setindex(Base.setindex(ptvec, 1.0, 2), 1.0, 3)
                    ntvec = Base.setindex(Base.setindex(ntvec, 1.0, 2), 1.0, 3)
                elseif type == _TC_MM
                    ptvec = Base.setindex(ptvec, 1.0, 3)
                    ntvec = Base.setindex(ntvec, 1.0, 3)
                end
                if go2jul && timfmt != 2
                    ptvec, ntvec = _to_jul2gr(ptvec), _to_jul2gr(ntvec)
                end
                if dozone && timfmt != 2
                    keep = type == _TC_SC
                    ptvec = _to_unzone(_lsk_table(ks, :noleapseconds), ptvec, hoff, moff, keep, values[_TC_SC])
                    ntvec = _to_unzone(_lsk_table(ks, :noleapseconds), ntvec, hoff, moff, keep, values[_TC_SC])
                end
            end
        end
    end
    n = hw
    while n > 0 && out[n] == _BLANK
        n -= 1
    end
    return _string_of(out, n)
end

"Move the text of `out[appnd:256]` to `appnd`, without the blanks before it, and blank the rest of the line (`out(appnd:) = ljust(out(appnd:))`); the bytes after `hw` are blank, and the result is the new bound."
@inline function _to_lstrip!(out, appnd::Int, hw::Int)
    appnd <= 256 || return hw
    k = appnd
    while k <= hw && out[k] == _BLANK
        k += 1
    end
    k > hw && return hw
    shift = k - appnd
    # Loop invariant: `out[appnd:j-1]` holds the moved text; the bytes read are at or after
    # `j`.
    for j in appnd:hw
        src = j + shift
        out[j] = src <= hw ? out[src] : _BLANK
    end
    return hw - shift
end

"The time vector `v` (year, month, day of the Julian calendar first) with the date on the Gregorian calendar."
function _to_jul2gr(v::SVector{7, Float64})
    gy, gm, gd, _ = jul2gr(_nint(v[1]), _nint(v[2]), _nint(v[3]))
    return SVector(Float64(gy), Float64(gm), Float64(gd), v[4], v[5], v[6], v[7])
end

"The time vector `v` of a zone `hoff:moff` moved to UTC without its seconds and normalized, with the seconds `sc` if `keep`."
function _to_unzone(l, v::SVector{7, Float64}, hoff::Float64, moff::Float64, keep::Bool, sc::Float64)
    w = _ttrans(l, _TT_YMDF, _TT_YMDF, (v[1], v[2], v[3], v[4] - hoff, v[5] - moff, 0.0, v[7]), Val(true))
    return SVector(w[1], w[2], w[3], w[4], w[5], keep ? sc : w[6], w[7])
end

# --- ET2UTC, ETCAL ---

"The format of `et2utc`: the first 4 characters without trailing blanks, any case; 0 if it is not one of them."
function _et2utc_format(format::AbstractString)
    cu = codeunits(format)
    n = min(4, length(cu))
    while n > 0 && cu[n] == UInt8(' ')
        n -= 1
    end
    for (code, name) in enumerate(("C", "D", "J", "ISOC", "ISOD"))
        nb = ncodeunits(name)
        nb == n || continue
        all(k -> _upper(cu[k]) == codeunit(name, k), 1:n) && return code
    end
    return 0
end

# A field of the time of day that is NaN (at et = ±floatmax()) is the smallest 32-bit
# integer after `i_dnnt`; et2utc then writes no digit and leaves the 00 of its template.
_et2utc_field(buf, n::Int) = n == typemin(Int32) ? _puts(buf, "00") : _putint(buf, n, 2)

@noinline _et2utc_nonfinite(x) =
    throw(SpiceError(:valueoutofrange, "et2utc: the epoch $x is not finite"))

"""
    et2utc([ctx,] et, format, prec) -> String63

Return the epoch `et` (seconds past J2000 TDB) as a UTC string, as
`et2utc_c`.
The string is a `String63` of
[InlineStrings.jl](https://github.com/JuliaStrings/InlineStrings.jl), stored inline, so
that the call allocates nothing. It compares equal to the `String` with the same
characters; `String(s)` converts it.

A leap-second kernel must be loaded. `format` selects the form; letter case is
ignored:

| `format` | Form                         |
|:---------|:-----------------------------|
| `"C"`    | `1986 APR 12 16:31:09.814`   |
| `"D"`    | `1986-102 // 16:31:09.814`   |
| `"J"`    | `JD 2446533.18834276`        |
| `"ISOC"` | `1986-04-12T16:31:09.814`    |
| `"ISOD"` | `1986-102T16:31:09.814`      |

`prec` is the number of decimal places of the seconds, or of the Julian date; a value below
0 counts as 0, and the string has at most 13 decimal places of seconds and 7 of a Julian
date, as in CSPICE. The fraction is rounded. The seconds are 60 inside a leap second. A year
before 1000 has `A.D.` or `B.C.` in the formats `C` and `D`.

Throws `SpiceError`:
- `:emptystring` if `format` is empty;
- `:invalidtimeformat` if it is not one of the five;
- `:noleapseconds` (format `"J"`) or `:missingtimeinfo` (the other formats) if no
  leap-second kernel is loaded, as in CSPICE;
- `:valueoutofrange` if `et` is infinite or NaN;
- `:yearoutofrange` if the year is before 1 A.D. in an ISO format.

For `abs(et)` above about 1.855e14 s, the string is that of a wrapped day number, as in
CSPICE: `et2utc(1e15, "C", 0)` gives `"5877595 B.C. JUN 23 13:45:31"`. At
`et = ±floatmax()` the time of day overflows and is written `00:00:00`, and the Julian
date `JD 0.000000`, as in CSPICE on x86.

!!! warning "Difference from CSPICE"
    CSPICE returns a string of an arbitrary epoch for an infinite or NaN `et`, such as
    `1971-12-31T00:00:00.000`; Almanac throws `SpiceError(:valueoutofrange)`.

# Examples
```julia
furnsh("naif0012.tls")
et2utc(0.0, "ISOC", 3)      # UTC at the epoch J2000 TDB
```

See also [`timout`](@ref), [`str2et`](@ref).

# References

- [NAIF documentation of `et2utc_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/et2utc_c.html)
"""
function et2utc(ks::KernelSet, et::Real, format::AbstractString, prec::Integer)::String63
    _chkfstr("et2utc", "format", format)                   # CHKFSTR of et2utc_c
    fmt = _et2utc_format(format)
    fmt == 0 && throw(
        SpiceError(
            :invalidtimeformat,
            "the format '$format' is not one of 'C', 'D', 'J', 'ISOC', 'ISOD'"
        )
    )
    # The Julian date comes from `ttrans_` (NOLEAPSECONDS), the other forms start with
    # `unitim_` (MISSINGTIMEINFO).
    l = _lsk_table(ks, fmt == 3 ? :noleapseconds : :missingtimeinfo)
    p = Int(clamp(prec, 0, 14))
    x = primal(et)
    isfinite(x) || _et2utc_nonfinite(x)
    buf = _ByteBuf()
    if fmt == 3                                            # J
        jd = _ttrans(l, _TT_TDB, _TT_JDUTC, _tvec(x))[1]
        # At et = ±floatmax() the date overflows to NaN, which `dpstrf` writes as
        # 0 with one decimal fewer than a zero.
        isnan(jd) && return _inline(_putn(_puts(buf, "JD 0."), UInt8('0'), min(p + 7, 14) - 1))
        return _inline(_dpstrf(_puts(buf, "JD"), jd, p + 7))
    end
    tai = _unitim(l, x, _US_TDB, _US_TAI)
    whole = floor(tai)
    scale = _POW10[p + 1]
    frac = _dnint(scale * (tai - whole))
    if frac == scale
        whole += 1.0
        frac = 0.0
    end
    calendar_style = fmt == 1 || fmt == 2
    if fmt == 1 || fmt == 4                                # C, ISOC
        tv = _ttrans(l, _TT_TAI, _TT_YMD, _tvec(whole))
        year, month, day = _nint(tv[1]), _nint(tv[2]), _nint(tv[3])
        hh, mi, sc = _nint(tv[4]), _nint(tv[5]), _nint(tv[6])
    else
        tv = _ttrans(l, _TT_TAI, _TT_YD, _tvec(whole))
        year, month, day = _nint(tv[1]), 1, _nint(tv[2])
        hh, mi, sc = _nint(tv[3]), _nint(tv[4]), _nint(tv[5])
    end
    if year >= 1000
        buf = _putint(buf, year)
    elseif year > 0
        buf = _putint(buf, year)
        calendar_style && (buf = _puts(buf, " A.D."))
    else
        calendar_style || throw(
            SpiceError(
                :yearoutofrange,
                "the year $(1 - year) B.C. cannot be written in an ISO format"
            )
        )
        buf = _putint(buf, 1 - year)
        buf = _puts(buf, " B.C.")
    end
    if fmt == 1
        buf = _bpush(buf, UInt8(' '))
        buf = _puts(buf, _MONTH_ABBR[month])
        buf = _bpush(buf, UInt8(' '))
        buf = _putint(buf, day, 2)
        buf = _bpush(buf, UInt8(' '))
    elseif fmt == 4
        buf = _bpush(buf, UInt8('-'))
        buf = _putint(buf, month, 2)
        buf = _bpush(buf, UInt8('-'))
        buf = _putint(buf, day, 2)
        buf = _bpush(buf, UInt8('T'))
    elseif fmt == 2
        buf = _bpush(buf, year < 1000 ? UInt8(' ') : UInt8('-'))
        buf = _putint(buf, day, 3)
        buf = _puts(buf, " // ")
    else
        buf = _bpush(buf, UInt8('-'))
        buf = _putint(buf, day, 3)
        buf = _bpush(buf, UInt8('T'))
    end
    buf = _bpush(_et2utc_field(buf, hh), UInt8(':'))
    buf = _bpush(_et2utc_field(buf, mi), UInt8(':'))
    buf = _et2utc_field(buf, sc)
    if p > 0
        # CSPICE writes `1 + fraction` with `dpstrf` and keeps the decimal point and the
        # `p` digits after it, so at most 13 places exist.
        n0 = _blen(buf)
        buf = _dpstrf(buf, frac / scale + 1.0, p + 1)
        dot = n0 + 1
        while dot <= _blen(buf) && _bget(buf, dot) != UInt8('.')
            dot += 1
        end
        dot > _blen(buf) && (dot = n0 + 1)
        keep = min(p + 1, _blen(buf) - dot + 1)
        buf = _bresize(_bmove(buf, n0 + 1, dot, keep), n0 + keep)
    end
    return _inline(buf)
end

"""
    etcal([ctx,] et) -> String63

Return the calendar string of `et` (seconds past J2000 TDB) on the formal calendar, on
which every day has 86400 seconds, as
`etcal_c`.
The string is a `String63`, as the one of [`et2utc`](@ref), so the call allocates
nothing.

The string has the form `1986 APR 12 16:31:09.814`. It is a TDB date without leap
seconds, and the call needs no kernel; `ctx` is
accepted and not used. Use
[`et2utc`](@ref) or [`timout`](@ref) for UTC. A year before 1000 has `A.D.` after it,
and a year before 1 is written with `B.C.`. The seconds are rounded to milliseconds,
but never up to 60. An epoch whose day number is outside the 32-bit integers gives
`Epoch before ...` or `Epoch after ...` with the first or last date that can be
written.

# Examples
```jldoctest
julia> etcal(0.0)
"2000 JAN 01 12:00:00.000"

julia> etcal(-1.0e11)
"1170 B.C. FEB 16 02:13:20.000"
```

# References

- [NAIF documentation of `etcal_c`](https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/etcal_c.html)
"""
function etcal(et::Real)::String63
    mynum = primal(et) + _HALFD
    q, secs = _rmaind(mynum, _SPD)
    dmxint = 2147483647.0
    dmnint = -2147483648.0
    messge = ""
    if !(q + _DN2000 >= dmnint + 1.0)
        q = dmnint - _DN2000 + 1.0
        messge = "Epoch before"
        secs = 0.0
    elseif q + _DN2000 > dmxint - 1.0
        q = dmxint - _DN2000 - 1.0
        messge = "Epoch after"
        secs = 0.0
    end
    daynum = Int(q + _DN2000)
    offset, daynum = fldmod(daynum, 146097)
    adjust = offset < 0
    year, month, day, _ = _calendar(daynum)
    year += offset * 400
    era = ""
    if adjust
        year = 1 - year
        era = "B.C."
    elseif year < 1000
        era = "A.D."
    end
    tsecs = trunc(Int, secs * 1.0e3)
    hours = div(tsecs, 3600000)
    tsecs -= hours * 3600000
    mins = div(tsecs, 60000)
    tsecs -= mins * 60000
    secs = Float64(tsecs) / 1.0e3
    secs + 5.0e-4 < 60.0 && (secs += 5.0e-4)
    secs = trunc(Int, secs * 1.0e3) / 1.0e3
    buf = _ByteBuf()
    if !isempty(messge)
        buf = _bpush(_puts(buf, messge), UInt8(' '))
    end
    year < 0 && (buf = _bpush(buf, UInt8('-')))
    buf = _putint(buf, abs(year))
    if !isempty(era)
        buf = _puts(_bpush(buf, UInt8(' ')), era)
    end
    buf = _bpush(_puts(_bpush(buf, UInt8(' ')), _MONTH_ABBR[month]), UInt8(' '))
    buf = _bpush(_putint(buf, day, 2), UInt8(' '))
    buf = _bpush(_putint(buf, hours, 2), UInt8(':'))
    buf = _bpush(_putint(buf, mins, 2), UInt8(':'))
    # The seconds: `dpstrf` with 6 digits, without its sign blank, a 0 before a leading
    # decimal point, cut to 6 characters.
    n0 = _blen(buf)
    buf = _dpstrf(buf, secs, 6)
    buf = _bdelete(buf, n0 + 1, _skip_blanks(buf, n0 + 1) - 1)
    n = _blen(buf) - n0
    if n >= 2 && _bget(buf, n0 + 2) == UInt8('.')
        buf = _binsert(buf, n0 + 1, UInt8('0'))
        n += 1
    end
    return _inline(_bresize(buf, n0 + min(n, 6)))
end
