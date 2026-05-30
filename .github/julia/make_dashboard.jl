using Printf

# --- ANSI colored dots (render fine in GitHub markdown) ---
const RED     = "🔴"
const GREEN   = "🟢"
const YELLOW  = "🟡"
const ORANGE  = "🟠"
const CYAN    = "⚪"
const MAGENTA = "🟣"

# --- Modes (match LAPACK/runscript.sh --mode and results/results-*.log) ---
const MODES = ["d", "dv", "b", "bv"]

RESULTS_DIR = get(ENV, "RESULTS_DIR", joinpath(@__DIR__, "..", "..", "results"))

# ---------------------------
# Load logs (results.log and/or results-d.log, results-dv.log, ...)
# Each line: routine:mode:status
# ---------------------------

results = Dict{String, Dict{String, String}}()
logfiles = String[]

if isdir(RESULTS_DIR)
    logfiles = filter(f -> endswith(f, ".log"), readdir(RESULTS_DIR; join=true))
    sort!(logfiles)
end

for file in logfiles
    for line in eachline(file)
        isempty(strip(line)) && continue
        parts = split(line, ":", limit=3)
        length(parts) != 3 && continue

        routine, mode, status = parts
        mode in MODES || continue

        if !haskey(results, routine)
            results[routine] = Dict(m => "SKIP" for m in MODES)
        end

        results[routine][mode] = status
    end
end

routines = sort(collect(keys(results)))

# ---------------------------
# Status → dot
# ---------------------------

const STATUS_TO_DOT = Dict(
    "PASS" => GREEN,
    "WARN" => YELLOW,
    "UNSTABLE" => ORANGE,
    "FAIL" => RED,
    "EXEC_FAIL" => RED,
    "SKIP" => CYAN,
    "MISSING" => MAGENTA,
    "BUILD_FAIL" => MAGENTA,
    "UNKNOWN" => MAGENTA,
)

# ---------------------------
# Write dashboard.md
# ---------------------------

open("dashboard.md", "w") do io
    println(io, "## Legend")
    println(io, "")
    println(io, "- $(GREEN) PASS")
    println(io, "- $(YELLOW) WARN")
    println(io, "- $(ORANGE) UNSTABLE")
    println(io, "- $(RED) FAIL / EXEC_FAIL")
    println(io, "- $(CYAN) SKIP")
    println(io, "- $(MAGENTA) UNKNOWN / BUILD_FAIL / MISSING")
    println(io, "")
    println(io, "---")
    println(io, "")

    println(io, "## Result logs")
    if isempty(logfiles)
        println(io, "")
        println(io, "_No results logs found under `$RESULTS_DIR`._")
    else
        for f in logfiles
            println(io, "- $(basename(f))")
        end
    end
    println(io, "")
    println(io, "---")
    println(io, "")

    println(io, "## Summary by Mode")
    for m in MODES
        counts = Dict(
            "PASS" => 0,
            "WARN" => 0,
            "UNSTABLE" => 0,
            "FAIL" => 0,
            "EXEC_FAIL" => 0,
            "SKIP" => 0,
            "UNKNOWN" => 0,
        )
        for r in routines
            status = get(results[r], m, "SKIP")
            if haskey(counts, status)
                counts[status] += 1
            else
                counts["UNKNOWN"] += 1
            end
        end
        println(io, "- **$m**: " *
            "$(GREEN) $(counts["PASS"]) " *
            "$(YELLOW) $(counts["WARN"]) " *
            "$(ORANGE) $(counts["UNSTABLE"]) " *
            "$(RED) $(counts["FAIL"] + counts["EXEC_FAIL"]) " *
            "$(CYAN) $(counts["SKIP"]) " *
            "$(MAGENTA) $(counts["UNKNOWN"])")
    end
    println(io, "")
    println(io, "---")
    println(io, "")

    if isempty(routines)
        println(io, "_No test results to display._")
    else
        println(io, "| Routine | " * join(MODES, " | ") * " |")
        println(io, "|---------|" * repeat("------|", length(MODES)))

        for r in routines
            line = "| $r "
            for m in MODES
                status = get(results[r], m, "SKIP")
                dot = get(STATUS_TO_DOT, status, CYAN)
                line *= "| $dot "
            end
            line *= "|"
            println(io, line)
        end
    end
end

println("Dashboard written to dashboard.md ✅")
if !isempty(logfiles)
    println("Loaded $(length(logfiles)) log file(s) from $RESULTS_DIR")
end
