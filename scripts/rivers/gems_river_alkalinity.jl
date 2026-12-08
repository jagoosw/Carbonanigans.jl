# River alkalinity from measured bicarbonate: copies of the yearly river files of ..._p_total with one more variable,
# Alk (10⁶ mol yr⁻¹ per cell), which at the mouths of the rivers of GEMS-GLORI (Meybeck & Ragu 2012,
# doi:10.1594/PANGAEA.804574; data/GEMS-GLORI_river-discharge_DB.tab) is their measured bicarbonate concentration ×
# discharge, and at every other mouth is the file's DIC scaled by one factor k. Written as ..._p_total_alk_gems;
# scripts/bgc_spinup.jl reads Alk from a river directory whose name has _alk_ in it, and takes alkalinity = DIC otherwise.
#
# Why: the model sets river alkalinity equal to RivR2O's DIC, mole for mole (the protocol's 1:1 rule), which is
# 43.6 Tmol yr⁻¹ against about 27–36 measured, and at single rivers is wrong by factors of 2–4 either way (the Amazon's
# DIC is 1.9 × its measured bicarbonate, the Congo's 3.8, the Niger's 4.3; the Mississippi's 0.40, the St Lawrence's
# 0.23). The DIC is on the right mouths, so it says where a river is, and how much the unmeasured ones carry.
#
# - Measured alkalinity of a river = median of its records' bicarbonate × median of its records' discharge. A river has
#   up to four records, alternative estimates from different sources and periods with none marked as preferred, so no
#   one is picked: the median is the middle one of three and the mean of two, and one stray value does not carry it.
# - The discharge is the actual one (after dams and withdrawals), the natural one only for a river with no actual value:
#   the bicarbonate was measured in the river as it is, and what reaches the sea is the actual flow (the Nile's is
#   0.3 km³ yr⁻¹ against 83 natural). An actual value above 3 × the river's natural one is dropped as a misprint (the
#   Yodo's 1180 against 9.68, the Save's 47 against 5).
# - The same measured value in every year: GEMS-GLORI has no time dimension.
# - The large rivers are put at mouths given by hand below (the true mouth, and a radius within which the largest DIC
#   cell is taken as the river's), because GEMS-GLORI's coordinates are often of a gauging station far inland (Amazon,
#   Lena, Indus, Rhine). Rivers sharing a mouth are summed on it (Ganges + Brahmaputra, Paraná + Uruguay). No test of
#   the DIC is applied to these: their cells were checked by eye, and the DIC's error there is what is being corrected.
# - Every other GEMS-GLORI river with bicarbonate and discharge is matched automatically, and kept only if all hold:
#     1. there is a DIC cell within 60 km (about one cell) of the GEMS-GLORI coordinates; the largest is the candidate;
#     2. the candidate is not the cell of a river given by hand, nor the candidate of any other GEMS-GLORI river, with
#        or without bicarbonate (then none of them gets it: the Manitoban Hayes, listed at the coordinates of the
#        Nunavut one, would otherwise take the Back's mouth);
#     3. the candidate's 1985–1995 DIC (in moles) is within a factor 3 of the measured alkalinity;
#     4. no second DIC cell within 100 km is as large as a third of the measured alkalinity (so only one cell around
#        could be the river);
#     5. the river is not a tributary or a branch of a river given by hand (`parts` below), and its GEMS-GLORI
#        coordinates are not a known misprint (`misprints` below: the Minho, listed at 8.85° E for 8.85° W, would
#        otherwise pass every test on a mouth in Corsica).
#   A river that fails is left unmatched, and its mouth gets k × DIC like any other.
# - k = Σ measured alkalinity ÷ Σ 1985–1995 DIC (moles) over the matched cells, one number for all years.
# - The DIC of a matched river whose 1985–1995 DIC is more than 3 × its measured alkalinity is scaled down to it, by
#   measured ÷ DIC in every year (the Nile, Yana, Orange, Shatt al Arab, Indus, Niger, Congo, ...): the land models
#   behind RivR2O give arid and dammed rivers the carbon of their whole basin (the Nile's DIC is 9 ×, its DOC 29 ×
#   the measured), and with the measured alkalinity beside it that DIC would enter the ocean nearly without alkalinity.
#   Only the DIC is scaled, and only at those cells; k is of the DIC as published.
# - No alkalinity where the DIC has none, in any year: also not at a matched cell, and not where the DIC is negative
#   (24 cells of 1901, fewer each year to 1904, among them the Douro's, which is matched).
# - Every other variable is that of ..._p_total, unchanged.
#
#   julia --project=. scripts/gems_river_alkalinity.jl           writes data/r2o_river_inputs_1901_2024_p_total_alk_gems
#   WRITE=false julia --project=. scripts/gems_river_alkalinity.jl      only the tables

using NCDatasets, Printf, Statistics

source      = get(ENV, "RIVER_SOURCE", "data/r2o_river_inputs_1901_2024_p_total")
target      = get(ENV, "RIVER_TARGET", source * "_alk_gems")
gems_file   = get(ENV, "GEMS_GLORI", "data/GEMS-GLORI_river-discharge_DB.tab")
write_files = parse(Bool, get(ENV, "WRITE", "true"))

carbon           = 12.011      # g mol⁻¹
bicarbonate      = 61.017      # g mol⁻¹
automatic_radius = 60          # km, for the candidate cell
ambiguity_radius = 100         # km, within which no second cell may fit
automatic_factor = 3           # the DIC within this factor of the measured alkalinity
misprint_factor  = 3           # actual discharge above this × natural is dropped
world_discharge  = 37_250      # km³ yr⁻¹, IMAGE-GNM's discharge to the ocean, for the share only

# name, true mouth (°E, °N), radius (km) within which the largest DIC cell is the river's, GEMS-GLORI names summed there
by_hand = [("Amazon", -50.5, -0.5, 250, ["Amazon"]), ("Tocantins/Pará", -48.8, -1.5, 120, ["Tocantins"]), ("Congo", 12.4, -6.0, 150, ["Zaire"]),
           ("Orinoco", -61.0, 9.0, 150, ["Orinoco"]), ("Changjiang", 121.8, 31.4, 150, ["Chang Jiang"]), ("Ganges-Brahmaputra", 90.7, 22.5, 150, ["Ganges", "Brahmaputra"]),
           ("Mississippi", -90.2, 29.3, 200, ["Mississippi"]), ("Yenisey", 82.5, 71.5, 200, ["Yenisey"]), ("Lena", 127.5, 73.0, 200, ["Lena"]),
           ("Ob", 69.5, 66.6, 150, ["Ob"]), ("Paraná+Uruguay", -58.4, -34.2, 150, ["Parana", "Uruguay"]), ("Mekong", 106.5, 10.0, 150, ["Mekong"]),
           ("Irrawaddy", 95.2, 15.9, 120, ["Irrawaddy"]), ("St Lawrence", -70.5, 47.2, 200, ["Saint Lawrence"]), ("Mackenzie", -134.7, 69.2, 150, ["Mackenzie"]),
           ("Amur", 140.8, 53.1, 150, ["Amur"]), ("Pearl", 113.5, 22.3, 120, ["Zhujiang"]), ("Columbia", -124.0, 46.2, 120, ["Columbia"]),
           ("Yukon", -164.8, 62.7, 150, ["Yukon"]), ("Danube", 29.6, 45.2, 120, ["Danube"]), ("Niger", 6.5, 4.5, 150, ["Niger"]),
           ("Indus", 67.6, 24.1, 120, ["Indus"]), ("Magdalena", -74.8, 11.0, 120, ["Magdalena"]), ("Kolyma", 161.3, 69.4, 120, ["Kolyma"]),
           ("Pechora", 54.2, 68.2, 120, ["Pechora"]), ("N Dvina", 40.5, 64.6, 120, ["N. Dvina"]), ("Yana", 136.0, 71.5, 100, ["Yana"]),
           ("Zambezi", 36.3, -18.8, 120, ["Zambezi"]), ("Nile", 31.2, 31.5, 120, ["Nile"]), ("Huang He", 118.8, 37.7, 120, ["Huang He"]),
           ("Shatt al Arab", 48.5, 30.0, 120, ["Shatt el Arab"]), ("Orange", 16.5, -28.6, 120, ["Orange"]),
           # the Rhine's DIC is not at its mouth but on the IJsselmeer cell (5.75° E, 52.75° N), 1.08 Tg C against 0.16 at the mouth: hence 150 km
           ("Rhine", 4.2, 52.0, 150, ["Rhine"]),
           ("Salween", 97.6, 16.5, 60, ["Salween"]), ("Fraser", -123.2, 49.1, 80, ["Fraser"]), ("Godavari", 82.2, 16.6, 100, ["Godavari"]),
           ("Hong", 106.6, 20.3, 100, ["Hong"]), ("Rhone", 4.8, 43.4, 80, ["Rhone"]), ("Sao Francisco", -36.4, -10.5, 100, ["Sao Francisco"]),
           ("Nelson", -92.7, 57.1, 100, ["Nelson"]), ("Senegal", -16.5, 16.0, 100, ["Senegal"])]

# GEMS-GLORI rivers that are part of a river given by hand, so already in its measured flux, and are not matched
parts = Dict("Peel" => "joins the Mackenzie in its delta", "Dongjiang" => "a branch of the Pearl (Zhujiang), within its basin area")

# GEMS-GLORI coordinates that are misprints (noticed in reading the matching tables; not a complete search)
misprints = Dict("Minho" => "8.85° E for 8.85° W", "Burdekin" => "47.42° E for 147.42° E", "Ameca" => "105.30° E for 105.30° W",
                 "Gauja" => "27.15° N for 57.15° N", "Tana" => "the Kenyan Tana at 22° S for about 2.5° S (the Norwegian one is not meant)")

# ---- GEMS-GLORI: one river per name and coordinates (Churchill, Colorado, Severn and Tana are each several rivers)
lines = readlines(gems_file); start = findfirst(==("*/"), lines)
header = split(lines[start+1], '\t'); rows = [split(line, '\t') for line in lines[start+2:end]]
column(name) = findfirst(h -> startswith(h, name), header)
number(row, c) = (c <= length(row) && !isempty(row[c])) ? something(tryparse(Float64, replace(row[c], r"[<>~#?]" => "")), NaN) : NaN
middle(x) = (y = filter(!isnan, x); isempty(y) ? NaN : median(y))
c_natural, c_actual, c_bicarbonate = column("Q [km**3/a] (natural"), column("Q [km**3/a] (actual"), column("[HCO3]-")

gems = map(unique((String(r[1]), number(r, 5), number(r, 6)) for r in rows)) do (name, φ, λ)
    records = filter(r -> r[1] == name && isequal(number(r, 5), φ) && isequal(number(r, 6), λ), rows)
    natural = middle([number(r, c_natural) for r in records])
    actual  = [number(r, c_actual) for r in records]
    dropped = filter(q -> !isnan(q) && !isnan(natural) && q > misprint_factor * natural, actual)
    actual  = middle(filter(q -> !(q in dropped), actual))
    hco3    = [number(r, c_bicarbonate) for r in records]
    (; name, country = String(records[1][2]), λ, φ, natural, actual, dropped, Q = isnan(actual) ? natural : actual, which = isnan(actual) ? "natural" : "actual",
       hco3 = middle(hco3) / bicarbonate * 1e3, records = count(!isnan, hco3))                                     # hco3: mmol m⁻³
end
alkalinity(r) = r.hco3 * r.Q                                                                                    # mmol m⁻³ × km³ yr⁻¹ = 10⁶ mol yr⁻¹
measured(r) = !isnan(r.hco3) && r.hco3 > 0 && !isnan(r.Q) && r.Q > 0 && !isnan(r.λ) && !isnan(r.φ)

# ---- the files' DIC, 1985–1995, in moles
files = filter(f -> occursin(r"^rivr2o_riverinputs_\d{4}\.nc$", f), readdir(source))
lon, lat = NCDataset(ds -> (Float64.(Array(ds["lon"])), Float64.(Array(ds["lat"]))), joinpath(source, files[1]))
moles(x) = (y = Float64.(coalesce.(x, 0.0)) ./ carbon; y[.!(y .> 0)] .= 0; y)                                     # 10⁶ g C → 10⁶ mol, nothing where missing
dic_moles(year) = NCDataset(ds -> moles(ds["DIC"][:, :]), joinpath(source, "rivr2o_riverinputs_$year.nc"))
dic = mean(dic_moles(year) for year in 1985:1995)

distance(λ₁, φ₁, λ₂, φ₂) = 111.2 * hypot((mod(λ₁ - λ₂ + 180, 360) - 180) * cosd((φ₁ + φ₂) / 2), φ₁ - φ₂)       # km
function cells_within(λ, φ, radius)                                                                             # DIC cells, the largest first
    found = CartesianIndex{2}[]
    for j in eachindex(lat), i in eachindex(lon)
        dic[i, j] > 0 && distance(λ, φ, lon[i], lat[j]) <= radius && push!(found, CartesianIndex(i, j))
    end
    sort(found, by = I -> (-dic[I], I[1], I[2]))
end

# ---- the rivers given by hand
matched = []           # (name, λ, φ of GEMS-GLORI, cell, km, Q, hco3, Alk, how)
for (name, λ, φ, radius, members) in by_hand
    rivers = map(members) do member
        k = findall(r -> r.name == member, gems)
        length(k) == 1 && measured(gems[k[1]]) || error("$member: not one GEMS-GLORI river with bicarbonate and discharge")
        gems[k[1]]
    end
    cells = cells_within(λ, φ, radius); isempty(cells) && error("$name: no DIC cell within $radius km")
    Q = sum(r.Q for r in rivers); A = sum(alkalinity, rivers)
    push!(matched, (; name, λ = rivers[1].λ, φ = rivers[1].φ, cell = cells[1], km = distance(λ, φ, lon[cells[1][1]], lat[cells[1][2]]), Q, hco3 = A / Q, alk = A, how = "hand"))
end
allunique(m.cell for m in matched) || error("two rivers given by hand on one cell")
hand_cells = Set(m.cell for m in matched); hand_names = Set(member for river in by_hand for member in river[5])

# ---- the others, automatically
unmatched = []         # (river, reason)
candidate_of = Dict{CartesianIndex{2}, Vector{String}}()      # every GEMS-GLORI river not given by hand, on the largest cell within the radius of its coordinates
for r in gems
    (r.name in hand_names || isnan(r.λ) || isnan(r.φ)) && continue
    cells = cells_within(r.λ, r.φ, automatic_radius)
    isempty(cells) || push!(get!(candidate_of, cells[1], String[]), r.name)
end
for r in gems
    r.name in hand_names && continue
    if !measured(r)
        push!(unmatched, (r, isnan(r.hco3) ? "no bicarbonate" : isnan(r.Q) ? "no discharge" : "no coordinates")); continue
    end
    haskey(parts, r.name) && (push!(unmatched, (r, parts[r.name])); continue)
    haskey(misprints, r.name) && r.country != "Norway" && (push!(unmatched, (r, "coordinates misprinted: " * misprints[r.name])); continue)
    cells = cells_within(r.λ, r.φ, automatic_radius); around = cells_within(r.λ, r.φ, ambiguity_radius); A = alkalinity(r)
    if isempty(cells)
        push!(unmatched, (r, "no DIC cell within $automatic_radius km"))
    elseif cells[1] in hand_cells
        push!(unmatched, (r, "its cell is that of " * first(m.name for m in matched if m.cell == cells[1])))
    elseif length(candidate_of[cells[1]]) > 1
        push!(unmatched, (r, @sprintf("cell %.2f° E %.2f° N also that of ", lon[cells[1][1]], lat[cells[1][2]]) * join(filter(!=(r.name), candidate_of[cells[1]]), ", ")))
    elseif !(1 / automatic_factor <= dic[cells[1]] / A <= automatic_factor)
        push!(unmatched, (r, @sprintf("DIC ÷ measured = %.2f at %.2f° E %.2f° N", dic[cells[1]] / A, lon[cells[1][1]], lat[cells[1][2]])))
    elseif any(I -> I != cells[1] && dic[I] >= A / automatic_factor, around)
        other = first(I for I in around if I != cells[1] && dic[I] >= A / automatic_factor)
        push!(unmatched, (r, @sprintf("two cells could be it (DIC ÷ measured %.2f, and %.2f within %d km)", dic[cells[1]] / A, dic[other] / A, ambiguity_radius)))
    else
        push!(matched, (; name = r.name, λ = r.λ, φ = r.φ, cell = cells[1], km = distance(r.λ, r.φ, lon[cells[1][1]], lat[cells[1][2]]), Q = r.Q, hco3 = r.hco3, alk = A, how = "auto"))
    end
end
allunique(m.cell for m in matched) || error("a cell matched twice")

# ---- k
ratio(m) = dic[m.cell] / m.alk
k = sum(m.alk for m in matched) / sum(dic[m.cell] for m in matched)
small = filter(m -> m.Q < 100, matched)
k_small = sum(m.alk for m in small) / sum(dic[m.cell] for m in small)
dic_excess_factor = 3      # a matched river's DIC above this × its measured alkalinity is scaled down to it
dic_scale = ones(size(dic))
for m in matched; ratio(m) > dic_excess_factor && (dic_scale[m.cell] = m.alk / dic[m.cell]); end
is_matched = falses(size(dic)); measured_alk = zeros(size(dic))
for m in matched; is_matched[m.cell] = true; measured_alk[m.cell] = m.alk; end

# a year's alkalinity (10⁶ mol yr⁻¹): the measured value at the matched cells, k × that year's DIC at the others, none where that year's DIC is none
year_alkalinity(d) = ifelse.(d .> 0, ifelse.(is_matched, measured_alk, k .* d), 0.0)
alk = year_alkalinity(dic)              # of the 1985–1995 mean DIC; the mean of the years' if every matched cell has DIC in each year (checked on writing)

# ---- tables
with = filter(measured, gems)
println("GEMS-GLORI: ", length(rows), " records, ", length(gems), " rivers, ", length(with), " with bicarbonate and discharge (", count(r -> r.records > 1, with), " of them with several bicarbonate records, ",
        count(r -> r.which == "natural", with), " on the natural discharge for want of an actual one)")
for r in gems; isempty(r.dropped) || println("  actual discharge dropped as a misprint: ", r.name, " ", r.dropped, " against natural ", r.natural); end

println("\n==== matched rivers (10⁶ mol = Gmol yr⁻¹; DIC: the files' 1985–1995 mean at the cell) ====")
@printf("%-22s%-5s%9s%8s%9s%8s%6s%8s%9s%10s%10s%8s\n", "river", "", "GEMS °E", "°N", "cell °E", "°N", "km", "Q km³", "HCO₃ µM", "measured", "DIC", "DIC÷m")
for m in sort(matched, by = m -> -m.Q)
    @printf("%-22s%-5s%9.2f%8.2f%9.2f%8.2f%6.0f%8.1f%9.0f%10.1f%10.1f%8.2f\n", first(m.name, 21), m.how, m.λ, m.φ, lon[m.cell[1]], lat[m.cell[2]], m.km, m.Q, m.hco3, m.alk, dic[m.cell], ratio(m))
end
println("(km: for a river given by hand, from the hand-given mouth to the cell; otherwise from the GEMS-GLORI coordinates. Rivers summed on a mouth show the first one's GEMS-GLORI coordinates.)")

hand = filter(m -> m.how == "hand", matched); auto = filter(m -> m.how == "auto", matched)
@printf("\n%d cells matched: %d by hand (%d GEMS-GLORI rivers), %d automatically\n", length(matched), length(hand), length(hand_names), length(auto))
@printf("discharge of the matched rivers %.0f km³ yr⁻¹ = %.0f%% of %d; their cells hold %.1f%% of the files' DIC (%.2f of %.2f Tmol yr⁻¹)\n", sum(m.Q for m in matched), 100 * sum(m.Q for m in matched) / world_discharge,
        world_discharge, 100 * sum(dic[is_matched]) / sum(dic), sum(dic[is_matched]) / 1e6, sum(dic) / 1e6)
@printf("measured alkalinity of the matched rivers %.2f Tmol yr⁻¹ (by hand %.2f, automatic %.2f)\n", sum(m.alk for m in matched) / 1e6, sum(m.alk for m in hand) / 1e6, sum(m.alk for m in auto) / 1e6)
@printf("\nk = %.4f (all %d matched cells)\n", k, length(matched))
@printf("k from the %d matched rivers below 100 km³ yr⁻¹ only: %.4f (not used); from the hand-given only %.4f, from the automatic only %.4f\n", length(small), k_small,
        sum(m.alk for m in hand) / sum(dic[m.cell] for m in hand), sum(m.alk for m in auto) / sum(dic[m.cell] for m in auto))
for out in (["Nile"], ["Nile", "Yana"])       # the two cells where the DIC is furthest above the measured flux
    keep = filter(m -> !(m.name in out), matched); keep_small = filter(m -> m.Q < 100, keep)
    @printf("  without %s: k %.4f, below 100 km³ yr⁻¹ %.4f (not used)\n", join(out, " and "), sum(m.alk for m in keep) / sum(dic[m.cell] for m in keep), sum(m.alk for m in keep_small) / sum(dic[m.cell] for m in keep_small))
end
r = sort(ratio.(auto)); @printf("automatic matches: DIC ÷ measured median %.2f, quartiles %.2f–%.2f (the factor-%d test cuts both tails)\n", median(r), quantile(r, 0.25), quantile(r, 0.75), automatic_factor)

println("\n==== GEMS-GLORI rivers with bicarbonate and discharge left unmatched (their mouths get k × DIC) ====")
@printf("%-26s%-16s%9s%8s%8s%9s%10s  %s\n", "river", "country", "GEMS °E", "°N", "Q km³", "HCO₃ µM", "measured", "reason")
left = filter(u -> measured(u[1]), unmatched)
for (r, reason) in sort(left, by = u -> -u[1].Q)
    @printf("%-26s%-16s%9.2f%8.2f%8.1f%9.0f%10.1f  %s\n", first(r.name, 25), first(r.country, 15), r.λ, r.φ, r.Q, r.hco3, alkalinity(r), reason)
end
@printf("%d rivers, %.0f km³ yr⁻¹, measured alkalinity %.2f Tmol yr⁻¹\n", length(left), sum(u[1].Q for u in left), sum(alkalinity(u[1]) for u in left) / 1e6)
for reason in ("no bicarbonate", "no discharge", "no coordinates")
    names = [u[1].name for u in unmatched if !measured(u[1]) && u[2] == reason]
    isempty(names) || println("\n", reason, " (", length(names), "): ", join(names, ", "))
end

# ---- totals
hudson(λ, φ) = -96 <= λ <= -64 && 51 <= φ <= 66 && !(λ > -70 && φ < 58)       # Hudson Bay, James Bay, Hudson Strait, Ungava Bay
white(λ, φ)  = 32 <= λ <= 45 && 63.5 <= φ <= 66
bering(λ, φ) = (λ <= -155 || λ >= 170) && 60 <= φ <= 66
north_atlantic(λ, φ) = 40 <= φ <= 65 && ((-80 <= λ <= -45 && !hudson(λ, φ)) || (-45 < λ <= -11) || (-11 < λ <= 30.5 && !(λ > -1 && φ < 46.2) && !(λ > 27 && φ < 48) && !white(λ, φ)))
regions = [("global", (λ, φ) -> true), ("north of 60° N", (λ, φ) -> φ > 60), ("Arctic Ocean: north of 66° N + White Sea", (λ, φ) -> φ > 66 || white(λ, φ)),
           ("pan-Arctic: + Bering 60–66° N + Hudson Bay", (λ, φ) -> φ > 66 || white(λ, φ) || bering(λ, φ) || hudson(λ, φ)),
           ("North Atlantic 40–65° N (no Mediterranean, Black Sea, Hudson Bay)", north_atlantic), ("tropics 23° S–23° N", (λ, φ) -> -23 <= φ <= 23)]
println("\n==== river alkalinity, 1985–1995 mean (Tmol yr⁻¹): before = the files' DIC mole for mole; after = Alk ====")
@printf("%-68s%8s%8s%10s%10s%9s%8s\n", "region", "before", "after", "measured", "k × DIC", "matched", "cells")
for (name, inside) in regions
    mask = [inside(lon[i], lat[j]) for i in eachindex(lon), j in eachindex(lat)]
    @printf("%-68s%8.2f%8.2f%10.2f%10.2f%9d%8d\n", name, sum(dic[mask]) / 1e6, sum(alk[mask]) / 1e6, sum(alk[mask .& is_matched]) / 1e6, sum(alk[mask .& .!is_matched]) / 1e6, count(mask .& is_matched), count(mask .& (dic .> 0)))
end
println("(published global river alkalinity: about 27–36 Tmol yr⁻¹)")

println("\n==== the 20 largest matched rivers by discharge (Tmol yr⁻¹) ====")
@printf("%-22s%8s%9s%8s%8s\n", "river", "Q km³", "before", "after", "after÷b")
for m in sort(matched, by = m -> -m.Q)[1:20]
    @printf("%-22s%8.0f%9.3f%8.3f%8.2f\n", m.name, m.Q, dic[m.cell] / 1e6, alk[m.cell] / 1e6, alk[m.cell] / dic[m.cell])
end

println("\n==== matched rivers whose DIC is scaled down to the measured alkalinity (DIC above $dic_excess_factor × it; Tg C yr⁻¹, 1985–1995) ====")
@printf("%-22s%8s%10s%10s%9s\n", "river", "Q km³", "DIC", "scaled", "factor")
for m in sort(filter(m -> dic_scale[m.cell] < 1, matched), by = m -> -dic[m.cell])
    @printf("%-22s%8.0f%10.2f%10.2f%9.3f\n", m.name, m.Q, dic[m.cell] * carbon / 1e6, dic[m.cell] * dic_scale[m.cell] * carbon / 1e6, dic_scale[m.cell])
end
@printf("DIC removed: %.1f Tg C yr⁻¹ of %.1f (%d rivers)\n", sum(dic .* (1 .- dic_scale)) * carbon / 1e6, sum(dic) * carbon / 1e6, count(<(1), dic_scale))

if write_files
    mkpath(target)
    totals = Dict{Int, Float64}()
    for file in files
        year = parse(Int, match(r"\d{4}", file).match)
        cp(joinpath(source, file), joinpath(target, file); force = true)
        NCDataset(joinpath(target, file), "a") do ds
            raw = ds["DIC"][:, :]; d = moles(raw)
            all(d[is_matched] .> 0) || println("$year: $(count(d[is_matched] .== 0)) matched cell(s) without DIC this year get no alkalinity; $(count(x -> !ismissing(x) && x < 0, raw)) cells of negative DIC in the file")
            values = year_alkalinity(d); totals[year] = sum(values)
            defVar(ds, "Alk", ifelse.(ismissing.(raw), missing, values), dimnames(ds["DIC"]); fillvalue = -999.0, attrib = ["units" => "10^6 mol yr-1", "name" => "River alkalinity export to the ocean",
                   "long_name" => "River alkalinity export to the ocean: at $(length(matched)) cells matched to GEMS-GLORI rivers, their measured bicarbonate x discharge, " *
                                  "the same every year; at every other cell of the DIC, $(round(k, digits = 4)) x this year's DIC in moles"])
            ds["DIC"][:, :] = map((v, f) -> ismissing(v) ? v : oftype(v, v * f), raw, dic_scale)
            ds.attrib["dic"] = "DIC scaled down to the measured alkalinity (in moles) at the $(count(<(1), dic_scale)) matched cells where its 1985-1995 mean was above " *
                               "$dic_excess_factor x it, by the same factor every year; OAEMIP scripts/gems_river_alkalinity.jl"
            ds.attrib["alkalinity"] = "Alk is the measured bicarbonate concentration x discharge of GEMS-GLORI (Meybeck & Ragu 2012, doi:10.1594/PANGAEA.804574) at the " *
                                      "$(length(matched)) DIC cells matched to its rivers, constant in time, and k = $(round(k, digits = 4)) x the DIC (in moles) elsewhere, k being " *
                                      "measured alkalinity / 1985-1995 DIC summed over the matched cells; OAEMIP scripts/gems_river_alkalinity.jl"
        end
    end
    println("\n==== global Alk as written (Tmol yr⁻¹) ====")
    for year in (1901, 1950, 1985, 1990, 1995, 2024); haskey(totals, year) && @printf("%d   %.3f\n", year, totals[year] / 1e6); end
    @printf("mean of 1985–1995   %.3f\n", mean(totals[year] for year in 1985:1995) / 1e6)
    @info "wrote $(length(files)) files to $target"
end
