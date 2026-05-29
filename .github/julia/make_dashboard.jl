using Printf

# --- ANSI colored dots (render fine in GitHub markdown) ---
const RED     = "🔴"
const GREEN   = "🟢"
const YELLOW  = "🟡"
const ORANGE  = "🟠"
const CYAN    = "⚪"
const MAGENTA = "🟣"

# --- Modes (match LAPACK/runscript.sh suffix scheme) ---
modes = ["d", "dv", "b", "bv"]

RESULTS_DIR = joinpath(@__DIR__, "..", "..", "results")

# ---------------------------
# Load logs
# ---------------------------

results = Dict{String,Dict{String,String}}()

logfiles = filter(f -> endswith(f, ".log"), readdir(RESULTS_DIR; join=true))

for file in logfiles
    for line in eachline(file)

        isempty(strip(line)) && continue

        parts = split(line, ":")

        if length(parts) != 3
            continue
        end

        routine, mode, status = parts

        if !haskey(results, routine)
            results[routine] = Dict(m => "SKIPPED" for m in modes)
        end

        results[routine][mode] = status
    end
end

routines = sort(collect(keys(results)))

# ---------------------------
# Status → dot
# ---------------------------

status_to_dot = Dict(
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
    # -------- Legend --------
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

    # -------- Summary per mode --------
    println(io, "## Summary by Mode")
    for m in modes
        counts = Dict(
            "PASS"=>0,
            "WARN"=>0,
            "UNSTABLE"=>0,
            "FAIL"=>0,
            "EXEC_FAIL"=>0,
            "SKIP"=>0,
            "UNKNOWN"=>0,
        )
        for r in routines
            status = get(results[r], m, "SKIP")
            counts[status] = get(counts, status, 0) + 1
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

    # -------- Table header --------
    println(io, "| Routine | " * join(modes, " | ") * " |")
    println(io, "|---------|" * repeat("------|", length(modes)))

    # -------- Table rows --------
    for r in routines
        line = "| $r "

        for m in modes
            status = get(results[r], m, "SKIP")
            dot = get(status_to_dot, status, CYAN)
            line *= "| $dot "
        end

        line *= "|"
        println(io, line)
    end
end

println("Dashboard written to dashboard.md ✅")
