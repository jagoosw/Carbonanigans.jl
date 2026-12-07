# A time indexing for a forcing record that covers only part of a run's forcing cycle, e.g. JRA55-do's rivers
# (1958--2019) in a run cycling ERA5 (1940--2025). Inside the record the series is read at the run's date; before
# it, the first `before_years` of the record are looped, and after it, the last `after_years`, so the seasonal cycle
# carries on outside the record instead of a `Clamp` holding one day's value for years. Whole cycles of the run
# wrap as `Cyclical(period)` does.
#
# The loops are whole multiples of the mean Gregorian year (365.2425 days), so the looped dates stay within a day
# of the calendar (the phase error is at most 0.75 days). Everything is arithmetic on the time in seconds, so it
# works in GPU kernels as well as on the CPU.
#
# Oceananigans finds a time series' snapshots through `interpolating_time_indices`, and its memory window through
# `time_index`, `memory_index` and `in_time_range`; this wraps an inner indexing (`Clamp()`, holding the end values
# for the half day past the last daily node) after mapping the time, and NumericalEarth's prefetching follows
# `time_index` too. Where the mapping jumps (into and out of the record, and back to the start of a loop) the next
# window is not where the prefetch predicted, so that reload is synchronous.

using Dates
using Oceananigans.OutputReaders: OutputReaders, Clamp, interpolating_time_indices, time_index, memory_index,
                                  in_time_range

struct LoopedRecordTime{FT, TI}
    period        :: FT # the run's forcing cycle (s)
    record_start  :: FT # run time at the start and end of the record (s)
    record_end    :: FT
    before_loop   :: FT # length of the part of the record looped before and after it (s)
    after_loop    :: FT
    series_origin :: FT # run time of the series' time zero, its first date (s)
    inner         :: TI
end

const mean_year = 365.2425 * 86400 # s

seconds_between(a, b) = Dates.value(Millisecond(b - a)) / 1000

"""
    LoopedRecordTime(; run_start, period, record_start, record_end, series_start,
                       before_years = 1, after_years = 1, inner = Clamp())

Map a run's time (seconds since `run_start`, cycling every `period` seconds) to the time of a series whose dates run
from `series_start` (its first date, its time zero) and whose record spans `record_start` to `record_end`.
"""
function LoopedRecordTime(; run_start, period, record_start, record_end, series_start,
                            before_years = 1, after_years = 1, inner = Clamp())

    return LoopedRecordTime(Float64(period),
                            seconds_between(run_start, record_start),
                            seconds_between(run_start, record_end),
                            before_years * mean_year,
                            after_years * mean_year,
                            seconds_between(run_start, series_start),
                            inner)
end

# The series time read at run time `t`
@inline function record_time(ti::LoopedRecordTime, t)
    τ = mod(t, ti.period)

    τᵇ = ti.record_start + mod(τ - ti.record_start, ti.before_loop) # the first `before_loop` of the record
    τᵃ = ti.record_end - ti.after_loop + mod(τ - ti.record_end, ti.after_loop) # its last `after_loop`

    τʳ = ifelse(τ < ti.record_start, τᵇ, ifelse(τ ≥ ti.record_end, τᵃ, τ))

    return τʳ - ti.series_origin
end

@inline OutputReaders.interpolating_time_indices(ti::LoopedRecordTime, times, t) =
    interpolating_time_indices(ti.inner, times, record_time(ti, t))

@inline OutputReaders.time_index(backend, ti::LoopedRecordTime, Nt, m)   = time_index(backend, ti.inner, Nt, m)
@inline OutputReaders.memory_index(backend, ti::LoopedRecordTime, Nt, n) = memory_index(backend, ti.inner, Nt, n)

OutputReaders.in_time_range(fts, ti::LoopedRecordTime, n₁, n₂) = in_time_range(fts, ti.inner, n₁, n₂)
