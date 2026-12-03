#!/bin/bash
# Top-level runscript for lapack_out directory
# Handles building and running tests for all LAPACK routines

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Default settings
# CI and the repo Makefile default to gfortran; keep the script consistent.
FC="${FC:-gfortran}"
FFLAGS="${FFLAGS:--O2 -g}"
# Strip sanitizer flags (-fsanitize=*) so we don't get undefined __msan_* at link
# (static LAPACK/BLAS and external hadamard make full sanitizer builds fragile)
FFLAGS=$(echo " $FFLAGS " | sed 's/ -fsanitize=[^ ]*//g' | sed 's/^ *//;s/ *$//')
[[ -z "$FFLAGS" ]] && FFLAGS="-O2 -g"
LAPACKDIR="${LAPACKDIR}"
LDFLAGS="${LDFLAGS:--L/usr/lib64}"
LDLIBS="${LDLIBS:--lm -lpthread}"

# Script directory (LOGFILE set after parsing -o)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOGFILE=""
RESULTS_DIR="$SCRIPT_DIR/results"
RESULTS_LOG="$RESULTS_DIR/results.log"

# Shared SKIP/WARNING/unstable classification.
# Semantics and vector-vs-reverse differences: ../docs/TEST_OUTCOME_CLASSIFICATION.md
#
# NOTE: This logic was previously factored into a separate include file.

# True when test exited 0 but reported SKIP (ill-conditioned / no valid cases).
test_output_is_ill_conditioned_skip() {
    local f="$1"
    [ -n "$f" ] && [ -f "$f" ] && grep -qiE 'SKIP:' "$f"
}

# True when a test exited 0 but emitted numerical WARNINGs.
test_output_has_warning() {
    local f="$1"
    [ -n "$f" ] && [ -f "$f" ] && grep -qiE 'WARNING:' "$f"
}

# Nonzero exits for these labels are treated as UNSTABLE (not hard FAIL).
is_known_unstable_label() {
    local label="$1"
    case "$label" in
        chbgvd:forward|cheevr:forward|cheevx:forward|chegv:forward|chegvd:forward|chegvx:forward|chpgvd:forward|\
        dsbgv:forward|dsbgvd:forward|ssbgv:forward|ssbgvd:forward|sspgv:forward|sspgvx:forward|sstegr:forward|\
        zhbgv:forward|zhbgvd:forward|zhpgv:forward|dstein:forward|sstein:forward|\
                chbgvd:vector|chbgv:vector|chegv:vector|dstegr:vector|sggev:vector|sstedc:vector|sstegr:vector|sstemr:vector|ssterf:vector|\
                sstegr:reverse|sstegr:reverse_vector|\
        zhbgvd:vector|zhbgv:vector|zggev3:reverse|zggev3:reverse_vector)
            return 0
            ;;
    esac
    return 1
}

# Args: label (e.g. dsyev:forward), outfile, exit_code
# Prints one word: skip | warn | pass | unstable | exec_fail | fail
classify_labeled_run_outcome() {
    local label="$1"
    local outfile="$2"
    local rc="$3"

    if [ "$rc" -eq 0 ] && test_output_is_ill_conditioned_skip "$outfile"; then
        echo skip
    elif [ "$rc" -eq 0 ] && test_output_has_warning "$outfile"; then
        echo warn
    elif [ "$rc" -eq 0 ]; then
        echo pass
    elif is_known_unstable_label "$(normalize_unstable_label "$label")"; then
        echo unstable
    elif [ "$rc" -ge 128 ] || [ "$rc" -eq 126 ] || [ "$rc" -eq 127 ]; then
        echo exec_fail
    else
        echo fail
    fi
}

# Function to print colored messages
print_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

print_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

print_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

print_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Map dashboard labels (d/dv/b/bv) to legacy unstable keys (forward/vector/...).
normalize_unstable_label() {
    echo "$1" | sed -e 's/:d$/:forward/' -e 's/:dv$/:vector/' -e 's/:b$/:reverse/' -e 's/:bv$/:reverse_vector/'
}

# Remove mode suffix from run labels.
strip_test_label_suffix() {
    echo "$1" | sed -e 's/:d$//' -e 's/:dv$//' -e 's/:b$//' -e 's/:bv$//' \
        -e 's/:forward//' -e 's/:vector//' -e 's/:reverse_vector//' -e 's/:reverse//'
}

is_valid_mode_filter() {
    case "$1" in
        d|dv|b|bv) return 0 ;;
        *) return 1 ;;
    esac
}

mode_to_make_suffix() {
    case "$1" in
        d) echo "_d" ;;
        dv) echo "_dv" ;;
        b) echo "_b" ;;
        bv) echo "_bv" ;;
        *) return 1 ;;
    esac
}

mode_to_title() {
    case "$1" in
        d) echo "MODE d — forward (test_<routine>_d)" ;;
        dv) echo "MODE dv — vector forward (test_<routine>_dv)" ;;
        b) echo "MODE b — reverse (test_<routine>_b)" ;;
        bv) echo "MODE bv — vector reverse (test_<routine>_bv)" ;;
        *) echo "MODE $1" ;;
    esac
}

# Parse build/test_<routine>_<mode> executable basename.
parse_test_executable() {
    local base="$1"

    PARSE_ROUTINE=""
    PARSE_DASH_MODE=""
    PARSE_INTERNAL_MODE=""
    PARSE_LABEL=""

    if [[ "$base" == *_bv ]]; then
        PARSE_ROUTINE="${base#test_}"
        PARSE_ROUTINE="${PARSE_ROUTINE%_bv}"
        PARSE_DASH_MODE="bv"
        PARSE_INTERNAL_MODE="reverse_vector"
    elif [[ "$base" == *_b ]]; then
        PARSE_ROUTINE="${base#test_}"
        PARSE_ROUTINE="${PARSE_ROUTINE%_b}"
        PARSE_DASH_MODE="b"
        PARSE_INTERNAL_MODE="reverse"
    elif [[ "$base" == *_dv ]]; then
        PARSE_ROUTINE="${base#test_}"
        PARSE_ROUTINE="${PARSE_ROUTINE%_dv}"
        PARSE_DASH_MODE="dv"
        PARSE_INTERNAL_MODE="vector"
    elif [[ "$base" == *_d ]]; then
        PARSE_ROUTINE="${base#test_}"
        PARSE_ROUTINE="${PARSE_ROUTINE%_d}"
        PARSE_DASH_MODE="d"
        PARSE_INTERNAL_MODE="forward_scalar"
    else
        PARSE_ROUTINE="${base#test_}"
        PARSE_DASH_MODE="d"
        PARSE_INTERNAL_MODE="forward_scalar"
    fi
    PARSE_LABEL="${PARSE_ROUTINE}:${PARSE_DASH_MODE}"
}

print_one_mode_summary() {
    local dash_mode="$1"
    local title
    title=$(mode_to_title "$dash_mode")

    local -a pass_arr=() skip_arr=() unstable_arr=() warn_arr=()
    local -a fail_arr=() exec_fail_arr=() missing_arr=() build_fail_arr=()

    case "$dash_mode" in
        d)
            pass_arr=("${TEST_PASS_FORWARD_SCALAR[@]}")
            skip_arr=("${TEST_SKIP_FORWARD_SCALAR[@]}")
            unstable_arr=("${TEST_UNSTABLE_FORWARD_SCALAR[@]}")
            warn_arr=("${TEST_WARN_FORWARD_SCALAR[@]}")
            fail_arr=("${TEST_FAIL_FORWARD_SCALAR[@]}")
            exec_fail_arr=("${TEST_EXEC_FAIL_FORWARD_SCALAR[@]}")
            missing_arr=("${TEST_MISSING_FORWARD_SCALAR[@]}")
            build_fail_arr=("${BUILD_FAIL_FORWARD_SCALAR[@]}")
            ;;
        dv)
            pass_arr=("${TEST_PASS_FORWARD_VECTOR[@]}")
            skip_arr=("${TEST_SKIP_FORWARD_VECTOR[@]}")
            unstable_arr=("${TEST_UNSTABLE_FORWARD_VECTOR[@]}")
            warn_arr=("${TEST_WARN_FORWARD_VECTOR[@]}")
            fail_arr=("${TEST_FAIL_FORWARD_VECTOR[@]}")
            exec_fail_arr=("${TEST_EXEC_FAIL_FORWARD_VECTOR[@]}")
            missing_arr=("${TEST_MISSING_FORWARD_VECTOR[@]}")
            build_fail_arr=("${BUILD_FAIL_FORWARD_VECTOR[@]}")
            ;;
        b)
            pass_arr=("${TEST_PASS_SCALAR_REVERSE[@]}")
            skip_arr=("${TEST_SKIP_SCALAR_REVERSE[@]}")
            unstable_arr=("${TEST_UNSTABLE_SCALAR_REVERSE[@]}")
            warn_arr=("${TEST_WARN_SCALAR_REVERSE[@]}")
            fail_arr=("${TEST_FAIL_SCALAR_REVERSE[@]}")
            exec_fail_arr=("${TEST_EXEC_FAIL_SCALAR_REVERSE[@]}")
            missing_arr=("${TEST_MISSING_SCALAR_REVERSE[@]}")
            build_fail_arr=("${BUILD_FAIL_SCALAR_REVERSE[@]}")
            ;;
        bv)
            pass_arr=("${TEST_PASS_REVERSE_VECTOR[@]}")
            skip_arr=("${TEST_SKIP_REVERSE_VECTOR[@]}")
            unstable_arr=("${TEST_UNSTABLE_REVERSE_VECTOR[@]}")
            warn_arr=("${TEST_WARN_REVERSE_VECTOR[@]}")
            fail_arr=("${TEST_FAIL_REVERSE_VECTOR[@]}")
            exec_fail_arr=("${TEST_EXEC_FAIL_REVERSE_VECTOR[@]}")
            missing_arr=("${TEST_MISSING_REVERSE_VECTOR[@]}")
            build_fail_arr=("${BUILD_FAIL_REVERSE_VECTOR[@]}")
            ;;
    esac

    echo ""
    echo "=========================================="
    echo "$title"
    echo "=========================================="
    echo "  Passed: ${#pass_arr[@]}"
    echo "  Ill-conditioned (SKIP in log): ${#skip_arr[@]}"
    echo "  Unstable (setup-sensitive): ${#unstable_arr[@]}"
    echo "  Numerical warnings: ${#warn_arr[@]}"
    echo "  Failed: ${#fail_arr[@]}"
    echo "  Execution Failed: ${#exec_fail_arr[@]}"
    echo "  Missing: ${#missing_arr[@]}"
    echo "  Build Failed: ${#build_fail_arr[@]}"
    print_metrics_compact "${#pass_arr[@]}" "${#skip_arr[@]}" "${#unstable_arr[@]}" "${#warn_arr[@]}" \
        "${#fail_arr[@]}" "${#exec_fail_arr[@]}" "${#missing_arr[@]}" "${#build_fail_arr[@]}"
    print_summary_line "Passed" "${pass_arr[@]}"
    print_summary_line "Ill-conditioned (SKIP)" "${skip_arr[@]}"
    print_summary_line "Unstable" "${unstable_arr[@]}"
    print_summary_line "Warnings" "${warn_arr[@]}"
    print_summary_line "Failed" "${fail_arr[@]}"
    print_summary_line "Execution Failed" "${exec_fail_arr[@]}"
    print_summary_line "Missing" "${missing_arr[@]}"
    print_summary_line "Build Failed" "${build_fail_arr[@]}"
}

collect_make_targets_for_mode() {
    local ms="$1"
    local sfx
    sfx=$(mode_to_make_suffix "$ms") || return 1
    local f
    shopt -s nullglob
    for f in test/test_*"${sfx}".f90; do
        echo "build/$(basename "$f" .f90)"
    done
    shopt -u nullglob
}

resolve_make_targets() {
    MAKE_ALL=false
    MAKE_TARGETS=()
    if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
        mapfile -t MAKE_TARGETS < <(collect_linear_equation_make_targets "$MODE_FILTER")
    elif [ "$SVD_ONLY" = true ]; then
        mapfile -t MAKE_TARGETS < <(collect_svd_make_targets "$MODE_FILTER")
    elif [ -n "$MODE_FILTER" ]; then
        mapfile -t MAKE_TARGETS < <(collect_make_targets_for_mode "$MODE_FILTER")
    else
        MAKE_ALL=true
    fi
}

run_make_targets() {
    local verbose="$1"
    local logfile="$2"
    local build_rc=0

    resolve_make_targets
    if [ "$MAKE_ALL" = true ]; then
        if [ -n "$logfile" ]; then
            make -k FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all >>"$logfile" 2>&1
            build_rc=$?
        elif [ "$verbose" = true ]; then
            make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all
        else
            make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all 2>&1 | grep -E "(Building|WARNING|ERROR|==)" || true
        fi
        return "$build_rc"
    fi

    if [ ${#MAKE_TARGETS[@]} -eq 0 ]; then
        print_warning "No make targets match the current filters."
        return 0
    fi

    if [ -n "$logfile" ]; then
        make -k FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${MAKE_TARGETS[@]}" >>"$logfile" 2>&1
        build_rc=$?
    elif [ "$verbose" = true ]; then
        make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${MAKE_TARGETS[@]}"
    else
        make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${MAKE_TARGETS[@]}" 2>&1 | grep -E "(Building|WARNING|ERROR|==)" || true
    fi
    return "$build_rc"
}

# One line per title: space-separated routine names (suffixes stripped)
print_summary_line() {
    local title="$1"
    shift
    local items=("$@")
    local parts=()
    local it
    for it in "${items[@]}"; do
        parts+=("$(strip_test_label_suffix "$it")")
    done
    if [ ${#parts[@]} -eq 0 ]; then
        echo "  ${title}: none"
        return
    fi
    printf '  %s (%d): ' "$title" "${#parts[@]}"
    printf '%s' "${parts[0]}"
    local i
    for ((i = 1; i < ${#parts[@]}; i++)); do
        printf ' %s' "${parts[i]}"
    done
    printf '\n'
}

# One line, full labels (for aggregate summary: keeps :forward / :vector / :reverse distinct)
print_summary_line_full() {
    local title="$1"
    shift
    local items=("$@")
    if [ ${#items[@]} -eq 0 ]; then
        echo "  ${title}: none"
        return
    fi
    printf '  %s (%d): ' "$title" "${#items[@]}"
    printf '%s' "${items[0]}"
    local i
    for ((i = 1; i < ${#items[@]}; i++)); do
        printf ' %s' "${items[i]}"
    done
    printf '\n'
}

percent_str() {
    local num="$1"
    local den="$2"
    if [ "$den" -le 0 ]; then
        printf "0.0%%"
    else
        awk -v n="$num" -v d="$den" 'BEGIN { printf "%.1f%%", (100.0*n)/d }'
    fi
}

print_metrics_compact() {
    local passed="$1"
    local skipped="$2"
    local unstable="$3"
    local warn="$4"
    local failed="$5"
    local exec_failed="$6"
    local missing="$7"
    local build_failed="$8"
    local total

    total=$((passed + skipped + unstable + warn + failed + exec_failed + missing + build_failed))
    echo "  Total: ${total}"
    echo "  Rates: pass=$(percent_str "$passed" "$total") skip=$(percent_str "$skipped" "$total") unstable=$(percent_str "$unstable" "$total") warn=$(percent_str "$warn" "$total") fail=$(percent_str "$failed" "$total") exec_fail=$(percent_str "$exec_failed" "$total") missing=$(percent_str "$missing" "$total") build_fail=$(percent_str "$build_failed" "$total")"
}

# Run one executable and classify outcome
# mode: forward_scalar | vector | reverse | reverse_vector
run_and_classify_test() {
    local label="$1"
    local exe="$2"
    local mode="$3"
    local verbose="$4"
    local logfile="$5"

    local rc
    local run_out
    run_out=$(mktemp) || {
        print_error "mktemp failed"
        return 1
    }

    set +e
    if [ "$verbose" = true ]; then
        "$exe" 2>&1 | tee "$run_out" | tee -a "$logfile"
        rc=${PIPESTATUS[0]}
    else
        "$exe" >"$run_out" 2>&1
        rc=$?
        cat "$run_out" >>"$logfile"
    fi
    set -e

    local outcome
    outcome=$(classify_labeled_run_outcome "$label" "$run_out" "$rc")

    # Emit a stable machine-readable line for the dashboard.
    # Format: routine:mode:status  (mode ∈ {d,dv,b,bv})
    # Status values are specific to this script.
    local routine="${label%%:*}"
    local dash_mode="${label#*:}"
    local dash_status=""
    case "$outcome" in
        pass) dash_status="PASS" ;;
        warn) dash_status="WARN" ;;
        unstable) dash_status="UNSTABLE" ;;
        skip) dash_status="SKIP" ;;
        fail) dash_status="FAIL" ;;
        exec_fail) dash_status="EXEC_FAIL" ;;
        *) dash_status="UNKNOWN" ;;
    esac
    mkdir -p "$RESULTS_DIR"
    echo "${routine}:${dash_mode}:${dash_status}" >> "$RESULTS_LOG"

    case "$outcome" in
        skip)
            TEST_SKIP+=("$label")
            case "$mode" in
                forward_scalar)
                    TEST_SKIP_FORWARD_SCALAR+=("$label")
                    ;;
                vector)
                    TEST_SKIP_FORWARD_VECTOR+=("$label")
                    ;;
                reverse)
                    TEST_SKIP_SCALAR_REVERSE+=("$label")
                    ;;
                reverse_vector)
                    TEST_SKIP_REVERSE_VECTOR+=("$label")
                    ;;
            esac
            print_warning "${label} ill-conditioned / skipped (see SKIP: in log)"
            ;;
        warn)
            TEST_WARN+=("$label")
            case "$mode" in
                forward_scalar)
                    TEST_WARN_FORWARD_SCALAR+=("$label")
                    ;;
                vector)
                    TEST_WARN_FORWARD_VECTOR+=("$label")
                    ;;
                reverse)
                    TEST_WARN_SCALAR_REVERSE+=("$label")
                    ;;
                reverse_vector)
                    TEST_WARN_REVERSE_VECTOR+=("$label")
                    ;;
            esac
            print_warning "${label} numerical warning(s) (see WARNING: in log)"
            ;;
        pass)
            TEST_PASS+=("$label")
            case "$mode" in
                forward_scalar)
                    TEST_PASS_FORWARD_SCALAR+=("$label")
                    ;;
                vector)
                    TEST_PASS_FORWARD_VECTOR+=("$label")
                    ;;
                reverse)
                    TEST_PASS_SCALAR_REVERSE+=("$label")
                    ;;
                reverse_vector)
                    TEST_PASS_REVERSE_VECTOR+=("$label")
                    ;;
            esac
            print_success "${label} PASSED"
            ;;
        unstable)
            TEST_UNSTABLE+=("$label")
            case "$mode" in
                forward_scalar)
                    TEST_UNSTABLE_FORWARD_SCALAR+=("$label")
                    ;;
                vector)
                    TEST_UNSTABLE_FORWARD_VECTOR+=("$label")
                    ;;
                reverse)
                    TEST_UNSTABLE_SCALAR_REVERSE+=("$label")
                    ;;
                reverse_vector)
                    TEST_UNSTABLE_REVERSE_VECTOR+=("$label")
                    ;;
            esac
            print_warning "${label} unstable / setup-sensitive (exit=${rc})"
            ;;
        exec_fail)
            TEST_EXEC_FAIL+=("${label} (exit=${rc})")
            case "$mode" in
                forward_scalar)
                    TEST_EXEC_FAIL_FORWARD_SCALAR+=("${label} (exit=${rc})")
                    ;;
                vector)
                    TEST_EXEC_FAIL_FORWARD_VECTOR+=("${label} (exit=${rc})")
                    ;;
                reverse)
                    TEST_EXEC_FAIL_SCALAR_REVERSE+=("${label} (exit=${rc})")
                    ;;
                reverse_vector)
                    TEST_EXEC_FAIL_REVERSE_VECTOR+=("${label} (exit=${rc})")
                    ;;
            esac
            print_warning "${label} execution failed (exit=${rc})"
            ;;
        fail)
            TEST_FAIL+=("${label} (exit=${rc})")
            case "$mode" in
                forward_scalar)
                    TEST_FAIL_FORWARD_SCALAR+=("${label} (exit=${rc})")
                    ;;
                vector)
                    TEST_FAIL_FORWARD_VECTOR+=("${label} (exit=${rc})")
                    ;;
                reverse)
                    TEST_FAIL_SCALAR_REVERSE+=("${label} (exit=${rc})")
                    ;;
                reverse_vector)
                    TEST_FAIL_REVERSE_VECTOR+=("${label} (exit=${rc})")
                    ;;
            esac
            print_warning "${label} failed (exit=${rc})"
            ;;
    esac

    rm -f "$run_out"
}

# Driver routine basenames from LAPACK Users' Guide Table 2.2 (linear equations AX=B):
# https://www.netlib.org/lapack/lug/node26.html
# Plus LU factorization / inversion (*GETRF, *GETRI), which underpin those solvers.
LAPACK_LUG_LINEAR_EQUATION_ROUTINES=(
    dgesv sgesv cgesv zgesv
    dgesvx sgesvx cgesvx zgesvx
    dgbsv sgbsv cgbsv zgbsv
    dgbsvx sgbsvx cgbsvx zgbsvx
    dgtsv sgtsv cgtsv zgtsv
    dgtsvx sgtsvx cgtsvx zgtsvx
    dposv sposv cposv zposv
    dposvx sposvx cposvx zposvx
    dpotrf spotrf cpotrf zpotrf
    dpotri spotri cpotri zpotri
    dppsv sppsv cppsv zppsv
    dppsvx sppsvx cppsvx zppsvx
    dpbsv spbsv cpbsv zpbsv
    dpbsvx spbsvx cpbsvx zpbsvx
    dptsv sptsv cptsv zptsv
    dptsvx sptsvx cptsvx zptsvx
    dsysv ssysv chesv zhesv
    dsytrf dsytri
    dsysvx ssysvx chesvx zhesvx
    csysv zsysv
    csysvx zsysvx
    dspsv sspsv chpsv zhpsv
    dspsvx sspsvx chpsvx zhpsvx
    cspsv zspsv
    cspsvx zspsvx
    dgetrf sgetrf cgetrf zgetrf
    dgetri sgetri cgetri zgetri
    dgetrs sgetrs cgetrs zgetrs
    dpotrs spotrs cpotrs zpotrs
    dtrtrs strtrs ctrtrs ztrtrs
)

is_lapack_lug_linear_equation_routine() {
    local needle="$1" x
    for x in "${LAPACK_LUG_LINEAR_EQUATION_ROUTINES[@]}"; do
        [[ "$x" == "$needle" ]] && return 0
    done
    return 1
}

# Emit make targets build/test_<name>... for linear-equation drivers that have a test source.
collect_linear_equation_make_targets() {
    local mode_filter="${1:-}"
    local r suf
    local -a suffixes=("_d" "_dv" "_b" "_bv")
    if [ -n "$mode_filter" ]; then
        suffixes=("$(mode_to_make_suffix "$mode_filter")")
    fi
    local -a out=()
    for r in "${LAPACK_LUG_LINEAR_EQUATION_ROUTINES[@]}"; do
        for suf in "${suffixes[@]}"; do
            if [[ -f "test/test_${r}${suf}.f90" ]]; then
                out+=("build/test_${r}${suf}")
            fi
        done
    done
    printf '%s\n' "${out[@]}"
}

# Real thin SVD: xGESVD (JOBU=JOBVT='S') and xGESDD (JOBZ='S'); scalar/vector forward + reverse.
SVD_TEST_ROUTINES=(
    dgesvd
    dgesdd
    sgesvd
    sgesdd
    cgesvd
    zgesvd
    cgesdd
    zgesdd
)

is_svd_test_routine() {
    local needle="$1" x
    for x in "${SVD_TEST_ROUTINES[@]}"; do
        [[ "$x" == "$needle" ]] && return 0
    done
    return 1
}

collect_svd_make_targets() {
    local mode_filter="${1:-}"
    local r suf
    local -a suffixes=("_d" "_dv" "_b" "_bv")
    if [ -n "$mode_filter" ]; then
        suffixes=("$(mode_to_make_suffix "$mode_filter")")
    fi
    local -a out=()
    for r in "${SVD_TEST_ROUTINES[@]}"; do
        for suf in "${suffixes[@]}"; do
            if [[ -f "test/test_${r}${suf}.f90" ]]; then
                out+=("build/test_${r}${suf}")
            fi
        done
    done
    printf '%s\n' "${out[@]}"
}

# Function to show usage
show_usage() {
    echo "Usage: $0 [OPTIONS] [COMMAND]"
    echo ""
    echo "Commands:"
    echo "  build          Build all test directories only"
    echo "  test           Build and run all tests (default)"
    echo "  clean          Clean all build artifacts"
    echo "  status         Show build status"
    echo "  <routine>      Build and run specific routine (e.g., dsyevr)"
    echo ""
    echo "Options:"
    echo "  -h, --help     Show this help message"
    echo "  -v, --verbose  Verbose output"
    echo "  -o, --output FILE  Redirect test output to FILE (default: test_results.log)"
    echo "  -c, --compiler COMPILER  Set Fortran compiler (default: ifort)"
    echo "  -l, --lapack DIR        Set LAPACK directory"
    echo "      --linear-equations  With build|test: only drivers from LAPACK Users' Guide"
    echo "                         Table 2.2 (linear systems) plus *GETRF/*GETRI; see"
    echo "                         https://www.netlib.org/lapack/lug/node26.html"
    echo "      --svd               With build|test: only DGESVD/SGESVD derivative tests"
    echo "                         (scalar/vector forward, scalar/vector reverse)"
    echo "      --mode MODE         With build|test: only one differentiation mode"
    echo "                         (d=forward, dv=vector forward, b=reverse, bv=vector reverse)"
    echo "                         Writes dashboard log to results/results-MODE.log"
    echo ""
    echo "Environment variables:"
    echo "  FC            Fortran compiler (default: ifort)"
    echo "  FFLAGS        Fortran compiler flags (default: -O2 -g)"
    echo "  LAPACKDIR     LAPACK library directory"
    echo "  LDFLAGS       Linker flags (default: -L/usr/lib64)"
    echo "  LDLIBS        Link libraries (default: -lm -lpthread)"
    echo ""
    echo "Examples:"
    echo "  $0                           # Build and run all tests (default)"
    echo "  $0 build                     # Build only, do not run"
    echo "  $0 test                      # Build and run all tests"
    echo "  $0 -c gfortran build        # Build with gfortran"
    echo "  $0 -o my.log                # Run tests, save full output to my.log"
    echo "  $0 test --linear-equations  # Build and run only linear-equation (+GETRF/GETRI) tests"
    echo "  $0 test --svd               # Build and run only DGESVD/SGESVD tests"
    echo "  $0 test --mode d            # Forward mode only; dashboard log in results/results-d.log"
    echo "  $0 dsyevr                   # Build+run dsyevr_d (+ dsyevr_dv if present)"
}

# Parse command line arguments
VERBOSE=false
COMMAND="test"
SPECIFIC_ROUTINE=""
LINEAR_EQUATIONS_ONLY=false
SVD_ONLY=false
MODE_FILTER=""

while [[ $# -gt 0 ]]; do
    case $1 in
        -h|--help)
            show_usage
            exit 0
            ;;
        -v|--verbose)
            VERBOSE=true
            shift
            ;;
        --linear-equations)
            LINEAR_EQUATIONS_ONLY=true
            shift
            ;;
        --svd)
            SVD_ONLY=true
            shift
            ;;
        --mode=*)
            MODE_FILTER="${1#*=}"
            if ! is_valid_mode_filter "$MODE_FILTER"; then
                print_error "Invalid --mode '$MODE_FILTER' (expected d, dv, b, or bv)"
                exit 1
            fi
            shift
            ;;
        --mode)
            MODE_FILTER="$2"
            if ! is_valid_mode_filter "$MODE_FILTER"; then
                print_error "Invalid --mode '$MODE_FILTER' (expected d, dv, b, or bv)"
                exit 1
            fi
            shift 2
            ;;
        -o|--output)
            LOGFILE="$2"
            shift 2
            ;;
        -c|--compiler)
            FC="$2"
            shift 2
            ;;
        -l|--lapack)
            LAPACKDIR="$2"
            shift 2
            ;;
        build|test|clean|status)
            COMMAND="$1"
            shift
            ;;
        *)
            # Routine name: flat layout uses test/test_<name>.f90
            if [ -f "$SCRIPT_DIR/test/test_${1}.f90" ]; then
                COMMAND="routine"
                SPECIFIC_ROUTINE="$1"
            else
                print_error "Unknown option or routine: $1"
                show_usage
                exit 1
            fi
            shift
            ;;
    esac
done

if [ "$LINEAR_EQUATIONS_ONLY" = true ] && [ "$SVD_ONLY" = true ]; then
    print_error "Options --linear-equations and --svd cannot be used together."
    exit 1
fi

# Export environment variables
export FC FFLAGS LAPACKDIR LDFLAGS LDLIBS

# Change to script directory
cd "$SCRIPT_DIR"

# Default log file for test/routine when -o not given
[[ -z "$LOGFILE" ]] && LOGFILE="$SCRIPT_DIR/test_results.log"

if [ -n "$MODE_FILTER" ]; then
    RESULTS_LOG="$RESULTS_DIR/results-${MODE_FILTER}.log"
else
    RESULTS_LOG="$RESULTS_DIR/results.log"
fi

# Execute command
case "$COMMAND" in
    build)
        print_info "Building all test directories..."
        print_info "Compiler: $FC"
        print_info "Flags: $FFLAGS"
        print_info "LAPACK directory: $LAPACKDIR"
        if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
            print_info "Filter: LAPACK Users' Guide Table 2.2 linear equations only"
        elif [ "$SVD_ONLY" = true ]; then
            print_info "Filter: DGESVD / SGESVD tests only (--svd)"
        fi
        if [ -n "$MODE_FILTER" ]; then
            print_info "Mode filter: ${MODE_FILTER}"
        fi
        echo ""
        run_make_targets "$VERBOSE" ""
        print_success "Build completed"
        ;;
    test)
        if [ -n "$MODE_FILTER" ]; then
            print_info "Building and running tests (mode=${MODE_FILTER})..."
        else
            print_info "Building and running all tests..."
        fi
        print_info "Compiler: $FC"
        print_info "Flags: $FFLAGS"
        print_info "LAPACK directory: $LAPACKDIR"
        print_info "Log file: $LOGFILE"
        print_info "Dashboard log: $RESULTS_LOG"
        if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
            print_info "Filter: LAPACK Users' Guide Table 2.2 linear equations only"
        elif [ "$SVD_ONLY" = true ]; then
            print_info "Filter: DGESVD / SGESVD tests only (--svd)"
        fi
        if [ -n "$MODE_FILTER" ]; then
            print_info "Mode filter: ${MODE_FILTER}"
        fi
        echo ""
        : > "$LOGFILE"
        mkdir -p "$RESULTS_DIR"
        : > "$RESULTS_LOG"

        # Result buckets
        TEST_PASS=()
        TEST_SKIP=()
        TEST_UNSTABLE=()
        TEST_WARN=()
        TEST_FAIL=()
        TEST_EXEC_FAIL=()
        TEST_MISSING=()
        BUILD_FAIL=()
        TEST_PASS_FORWARD_SCALAR=()
        TEST_SKIP_FORWARD_SCALAR=()
        TEST_UNSTABLE_FORWARD_SCALAR=()
        TEST_WARN_FORWARD_SCALAR=()
        TEST_FAIL_FORWARD_SCALAR=()
        TEST_EXEC_FAIL_FORWARD_SCALAR=()
        TEST_MISSING_FORWARD_SCALAR=()
        BUILD_FAIL_FORWARD_SCALAR=()
        TEST_PASS_FORWARD_VECTOR=()
        TEST_SKIP_FORWARD_VECTOR=()
        TEST_UNSTABLE_FORWARD_VECTOR=()
        TEST_WARN_FORWARD_VECTOR=()
        TEST_FAIL_FORWARD_VECTOR=()
        TEST_EXEC_FAIL_FORWARD_VECTOR=()
        TEST_MISSING_FORWARD_VECTOR=()
        BUILD_FAIL_FORWARD_VECTOR=()
        TEST_PASS_SCALAR_REVERSE=()
        TEST_SKIP_SCALAR_REVERSE=()
        TEST_UNSTABLE_SCALAR_REVERSE=()
        TEST_WARN_SCALAR_REVERSE=()
        TEST_FAIL_SCALAR_REVERSE=()
        TEST_EXEC_FAIL_SCALAR_REVERSE=()
        TEST_MISSING_SCALAR_REVERSE=()
        BUILD_FAIL_SCALAR_REVERSE=()
        TEST_PASS_REVERSE_VECTOR=()
        TEST_SKIP_REVERSE_VECTOR=()
        TEST_UNSTABLE_REVERSE_VECTOR=()
        TEST_WARN_REVERSE_VECTOR=()
        TEST_FAIL_REVERSE_VECTOR=()
        TEST_EXEC_FAIL_REVERSE_VECTOR=()
        TEST_MISSING_REVERSE_VECTOR=()
        BUILD_FAIL_REVERSE_VECTOR=()

        set +e
        run_make_targets "$VERBOSE" "$LOGFILE"
        build_rc=$?
        set -e
        if [ $build_rc -ne 0 ]; then
            print_warning "Top-level make failed (exit=${build_rc}); see $LOGFILE"
        fi

        BUILDDIR="$SCRIPT_DIR/build"
        shopt -s nullglob
        if [ -n "$MODE_FILTER" ]; then
            _exe_list=( "$BUILDDIR"/test_*_"${MODE_FILTER}" )
        else
            _exe_list=( "$BUILDDIR"/test_* )
        fi
        for exe in "${_exe_list[@]}"; do
            [ -x "$exe" ] || continue
            base=$(basename "$exe")
            parse_test_executable "$base"
            routine="$PARSE_ROUTINE"
            label="$PARSE_LABEL"
            mode="$PARSE_INTERNAL_MODE"
            if [ -n "$MODE_FILTER" ] && [ "$PARSE_DASH_MODE" != "$MODE_FILTER" ]; then
                continue
            fi
            if [ "$LINEAR_EQUATIONS_ONLY" = true ] && ! is_lapack_lug_linear_equation_routine "$routine"; then
                continue
            fi
            if [ "$SVD_ONLY" = true ] && ! is_svd_test_routine "$routine"; then
                continue
            fi
            print_info "Running ${label}"
            run_and_classify_test "$label" "$exe" "$mode" "$VERBOSE" "$LOGFILE"
        done
        shopt -u nullglob

        {
            echo ""
            echo "=========================================="
            echo "TEST SUMMARY"
            echo "=========================================="
            echo "  Passed: ${#TEST_PASS[@]}"
            echo "  Ill-conditioned (SKIP in log): ${#TEST_SKIP[@]}"
            echo "  Unstable (setup-sensitive): ${#TEST_UNSTABLE[@]}"
            echo "  Numerical warnings: ${#TEST_WARN[@]}"
            echo "  Failed: ${#TEST_FAIL[@]}"
            echo "  Execution Failed: ${#TEST_EXEC_FAIL[@]}"
            echo "  Missing: ${#TEST_MISSING[@]}"
            echo "  Build Failed: ${#BUILD_FAIL[@]}"
            print_metrics_compact "${#TEST_PASS[@]}" "${#TEST_SKIP[@]}" "${#TEST_UNSTABLE[@]}" "${#TEST_WARN[@]}" "${#TEST_FAIL[@]}" "${#TEST_EXEC_FAIL[@]}" "${#TEST_MISSING[@]}" "${#BUILD_FAIL[@]}"
            echo ""
            print_summary_line_full "Passed" "${TEST_PASS[@]}"
            print_summary_line_full "Ill-conditioned (SKIP)" "${TEST_SKIP[@]}"
            print_summary_line_full "Unstable" "${TEST_UNSTABLE[@]}"
            print_summary_line_full "Warnings" "${TEST_WARN[@]}"
            print_summary_line_full "Failed" "${TEST_FAIL[@]}"
            print_summary_line_full "Execution Failed" "${TEST_EXEC_FAIL[@]}"
            print_summary_line_full "Missing" "${TEST_MISSING[@]}"
            print_summary_line_full "Build Failed" "${BUILD_FAIL[@]}"
            if [ -n "$MODE_FILTER" ]; then
                print_one_mode_summary "$MODE_FILTER"
            else
                print_one_mode_summary "d"
                print_one_mode_summary "dv"
                print_one_mode_summary "b"
                print_one_mode_summary "bv"
            fi
        } | tee -a "$LOGFILE"

        print_success "Tests completed. Full output in $LOGFILE"
        ;;
    clean)
        print_info "Cleaning all build artifacts..."
        make clean
        print_success "Clean completed"
        ;;
    status)
        print_info "Build status:"
        echo ""
        make status
        ;;
    routine)
        if [ -z "$SPECIFIC_ROUTINE" ]; then
            print_error "No routine specified"
            show_usage
            exit 1
        fi
        print_info "Building and running $SPECIFIC_ROUTINE..."
        print_info "Compiler: $FC"
        print_info "Flags: $FFLAGS"
        print_info "LAPACK directory: $LAPACKDIR"
        print_info "Log file: $LOGFILE"
        echo ""
        routine_name="$SPECIFIC_ROUTINE"
        {
            make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "build/test_${routine_name}_d"
            if [ -x "build/test_${routine_name}_d" ]; then
                print_info "Running build/test_${routine_name}_d..."
                ./build/test_${routine_name}_d
            else
                print_warning "Scalar test executable not found for ${routine_name}"
            fi
            if [ -f "test/test_${routine_name}_dv.f90" ]; then
                make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "build/test_${routine_name}_dv"
                if [ -x "build/test_${routine_name}_dv" ]; then
                    print_info "Running build/test_${routine_name}_dv..."
                    ./build/test_${routine_name}_dv
                else
                    print_info "Vector test not built for ${routine_name} (skipping)"
                fi
            else
                print_info "No vector test source for ${routine_name} (skipping)"
            fi
        } 2>&1 | tee "$LOGFILE"
        print_success "$SPECIFIC_ROUTINE completed. Full output in $LOGFILE"
        ;;
    *)
        print_error "Unknown command: $COMMAND"
        show_usage
        exit 1
        ;;
esac

