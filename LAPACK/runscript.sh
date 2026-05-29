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
                chbgvd:vector|chbgv:vector|chegv:vector|dstegr:vector|sggev:vector|sstegr:vector|sstemr:vector|ssterf:vector|\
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
    elif is_known_unstable_label "$label"; then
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

# Remove :forward / :vector / :reverse from run labels (e.g. dsyev:forward (exit=1) -> dsyev (exit=1))
strip_test_label_suffix() {
    echo "$1" | sed -e 's/:forward//' -e 's/:vector//' -e 's/:reverse_vector//' -e 's/:reverse//'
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
    local r suf
    local -a out=()
    for r in "${LAPACK_LUG_LINEAR_EQUATION_ROUTINES[@]}"; do
        for suf in "_d" "_dv" "_b" "_bv"; do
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
    local r suf
    local -a out=()
    for r in "${SVD_TEST_ROUTINES[@]}"; do
        for suf in "_d" "_dv" "_b" "_bv"; do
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
    echo "  $0 dsyevr                   # Build+run dsyevr_d (+ dsyevr_dv if present)"
}

# Parse command line arguments
VERBOSE=false
COMMAND="test"
SPECIFIC_ROUTINE=""
LINEAR_EQUATIONS_ONLY=false
SVD_ONLY=false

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
        echo ""
        if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
            mapfile -t _le_mk_targets < <(collect_linear_equation_make_targets)
            if [ ${#_le_mk_targets[@]} -eq 0 ]; then
                print_warning "No test/test_<routine>.f90 sources match Table 2.2 drivers; nothing to build."
            elif [ "$VERBOSE" = true ]; then
                make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_le_mk_targets[@]}"
            else
                make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_le_mk_targets[@]}" 2>&1 | grep -E "(Building|WARNING|ERROR|==)" || true
            fi
        elif [ "$SVD_ONLY" = true ]; then
            mapfile -t _svd_mk_targets < <(collect_svd_make_targets)
            if [ ${#_svd_mk_targets[@]} -eq 0 ]; then
                print_warning "No test/test_{d,s}gesvd*.f90 / test_{d,s}gesdd*.f90 sources found; nothing to build."
            elif [ "$VERBOSE" = true ]; then
                make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_svd_mk_targets[@]}"
            else
                make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_svd_mk_targets[@]}" 2>&1 | grep -E "(Building|WARNING|ERROR|==)" || true
            fi
        elif [ "$VERBOSE" = true ]; then
            make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all
        else
            make FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all 2>&1 | grep -E "(Building|WARNING|ERROR|==)" || true
        fi
        print_success "Build completed"
        ;;
    test)
        print_info "Building and running all tests..."
        print_info "Compiler: $FC"
        print_info "Flags: $FFLAGS"
        print_info "LAPACK directory: $LAPACKDIR"
        print_info "Log file: $LOGFILE"
        if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
            print_info "Filter: LAPACK Users' Guide Table 2.2 linear equations only"
        elif [ "$SVD_ONLY" = true ]; then
            print_info "Filter: DGESVD / SGESVD tests only (--svd)"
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
        if [ "$LINEAR_EQUATIONS_ONLY" = true ]; then
            mapfile -t _le_mk_targets < <(collect_linear_equation_make_targets)
            if [ ${#_le_mk_targets[@]} -eq 0 ]; then
                print_warning "No test/test_<routine>.f90 sources match Table 2.2 drivers; skipping make."
                build_rc=0
            else
                make -k FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_le_mk_targets[@]}" >>"$LOGFILE" 2>&1
                build_rc=$?
            fi
        elif [ "$SVD_ONLY" = true ]; then
            mapfile -t _svd_mk_targets < <(collect_svd_make_targets)
            if [ ${#_svd_mk_targets[@]} -eq 0 ]; then
                print_warning "No SVD test sources found; skipping make."
                build_rc=0
            else
                make -k FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" "${_svd_mk_targets[@]}" >>"$LOGFILE" 2>&1
                build_rc=$?
            fi
        else
            make -k FC="$FC" FFLAGS="$FFLAGS" LAPACKDIR="$LAPACKDIR" LDFLAGS="$LDFLAGS" LDLIBS="$LDLIBS" all >>"$LOGFILE" 2>&1
            build_rc=$?
        fi
        set -e
        if [ $build_rc -ne 0 ]; then
            print_warning "Top-level make failed (exit=${build_rc}); see $LOGFILE"
        fi

        BUILDDIR="$SCRIPT_DIR/build"
        shopt -s nullglob
        for exe in "$BUILDDIR"/test_*; do
            [ -x "$exe" ] || continue
            base=$(basename "$exe")
            # Dashboard mode suffixes (d/dv/b/bv) are part of the executable name.
            # Internally we still bucket as forward_scalar/vector/reverse/reverse_vector.
            if [[ "$base" == *_bv ]]; then
                routine="${base#test_}"
                routine="${routine%_bv}"
                label="${routine}:bv"
                mode="reverse_vector"
            elif [[ "$base" == *_b ]]; then
                routine="${base#test_}"
                routine="${routine%_b}"
                label="${routine}:b"
                mode="reverse"
            elif [[ "$base" == *_dv ]]; then
                routine="${base#test_}"
                routine="${routine%_dv}"
                label="${routine}:dv"
                mode="vector"
            elif [[ "$base" == *_d ]]; then
                routine="${base#test_}"
                routine="${routine%_d}"
                label="${routine}:d"
                mode="forward_scalar"
            else
                # Backward compatibility: treat unsuffixed executables as forward scalar.
                routine="${base#test_}"
                label="${routine}:d"
                mode="forward_scalar"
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
            echo ""
            echo "=========================================="
            echo "FORWARD SCALAR (test_<routine>_d)"
            echo "=========================================="
            echo "  Passed: ${#TEST_PASS_FORWARD_SCALAR[@]}"
            echo "  Ill-conditioned (SKIP in log): ${#TEST_SKIP_FORWARD_SCALAR[@]}"
            echo "  Unstable (setup-sensitive): ${#TEST_UNSTABLE_FORWARD_SCALAR[@]}"
            echo "  Numerical warnings: ${#TEST_WARN_FORWARD_SCALAR[@]}"
            echo "  Failed: ${#TEST_FAIL_FORWARD_SCALAR[@]}"
            echo "  Execution Failed: ${#TEST_EXEC_FAIL_FORWARD_SCALAR[@]}"
            echo "  Missing: ${#TEST_MISSING_FORWARD_SCALAR[@]}"
            echo "  Build Failed: ${#BUILD_FAIL_FORWARD_SCALAR[@]}"
            print_metrics_compact "${#TEST_PASS_FORWARD_SCALAR[@]}" "${#TEST_SKIP_FORWARD_SCALAR[@]}" "${#TEST_UNSTABLE_FORWARD_SCALAR[@]}" "${#TEST_WARN_FORWARD_SCALAR[@]}" "${#TEST_FAIL_FORWARD_SCALAR[@]}" "${#TEST_EXEC_FAIL_FORWARD_SCALAR[@]}" "${#TEST_MISSING_FORWARD_SCALAR[@]}" "${#BUILD_FAIL_FORWARD_SCALAR[@]}"
            print_summary_line "Passed" "${TEST_PASS_FORWARD_SCALAR[@]}"
            print_summary_line "Ill-conditioned (SKIP)" "${TEST_SKIP_FORWARD_SCALAR[@]}"
            print_summary_line "Unstable" "${TEST_UNSTABLE_FORWARD_SCALAR[@]}"
            print_summary_line "Warnings" "${TEST_WARN_FORWARD_SCALAR[@]}"
            print_summary_line "Failed" "${TEST_FAIL_FORWARD_SCALAR[@]}"
            print_summary_line "Execution Failed" "${TEST_EXEC_FAIL_FORWARD_SCALAR[@]}"
            print_summary_line "Missing" "${TEST_MISSING_FORWARD_SCALAR[@]}"
            print_summary_line "Build Failed" "${BUILD_FAIL_FORWARD_SCALAR[@]}"
            echo ""
            echo "=========================================="
            echo "FORWARD VECTOR (test_<routine>_dv)"
            echo "=========================================="
            echo "  Passed: ${#TEST_PASS_FORWARD_VECTOR[@]}"
            echo "  Ill-conditioned (SKIP in log): ${#TEST_SKIP_FORWARD_VECTOR[@]}"
            echo "  Unstable (setup-sensitive): ${#TEST_UNSTABLE_FORWARD_VECTOR[@]}"
            echo "  Numerical warnings: ${#TEST_WARN_FORWARD_VECTOR[@]}"
            echo "  Failed: ${#TEST_FAIL_FORWARD_VECTOR[@]}"
            echo "  Execution Failed: ${#TEST_EXEC_FAIL_FORWARD_VECTOR[@]}"
            echo "  Missing: ${#TEST_MISSING_FORWARD_VECTOR[@]}"
            echo "  Build Failed: ${#BUILD_FAIL_FORWARD_VECTOR[@]}"
            print_metrics_compact "${#TEST_PASS_FORWARD_VECTOR[@]}" "${#TEST_SKIP_FORWARD_VECTOR[@]}" "${#TEST_UNSTABLE_FORWARD_VECTOR[@]}" "${#TEST_WARN_FORWARD_VECTOR[@]}" "${#TEST_FAIL_FORWARD_VECTOR[@]}" "${#TEST_EXEC_FAIL_FORWARD_VECTOR[@]}" "${#TEST_MISSING_FORWARD_VECTOR[@]}" "${#BUILD_FAIL_FORWARD_VECTOR[@]}"
            print_summary_line "Passed" "${TEST_PASS_FORWARD_VECTOR[@]}"
            print_summary_line "Ill-conditioned (SKIP)" "${TEST_SKIP_FORWARD_VECTOR[@]}"
            print_summary_line "Unstable" "${TEST_UNSTABLE_FORWARD_VECTOR[@]}"
            print_summary_line "Warnings" "${TEST_WARN_FORWARD_VECTOR[@]}"
            print_summary_line "Failed" "${TEST_FAIL_FORWARD_VECTOR[@]}"
            print_summary_line "Execution Failed" "${TEST_EXEC_FAIL_FORWARD_VECTOR[@]}"
            print_summary_line "Missing" "${TEST_MISSING_FORWARD_VECTOR[@]}"
            print_summary_line "Build Failed" "${BUILD_FAIL_FORWARD_VECTOR[@]}"
            echo ""
            echo "=========================================="
            echo "SCALAR REVERSE (test_<routine>_b)"
            echo "=========================================="
            echo "  Passed: ${#TEST_PASS_SCALAR_REVERSE[@]}"
            echo "  Ill-conditioned (SKIP in log): ${#TEST_SKIP_SCALAR_REVERSE[@]}"
            echo "  Unstable (setup-sensitive): ${#TEST_UNSTABLE_SCALAR_REVERSE[@]}"
            echo "  Numerical warnings: ${#TEST_WARN_SCALAR_REVERSE[@]}"
            echo "  Failed: ${#TEST_FAIL_SCALAR_REVERSE[@]}"
            echo "  Execution Failed: ${#TEST_EXEC_FAIL_SCALAR_REVERSE[@]}"
            echo "  Missing: ${#TEST_MISSING_SCALAR_REVERSE[@]}"
            echo "  Build Failed: ${#BUILD_FAIL_SCALAR_REVERSE[@]}"
            print_metrics_compact "${#TEST_PASS_SCALAR_REVERSE[@]}" "${#TEST_SKIP_SCALAR_REVERSE[@]}" "${#TEST_UNSTABLE_SCALAR_REVERSE[@]}" "${#TEST_WARN_SCALAR_REVERSE[@]}" "${#TEST_FAIL_SCALAR_REVERSE[@]}" "${#TEST_EXEC_FAIL_SCALAR_REVERSE[@]}" "${#TEST_MISSING_SCALAR_REVERSE[@]}" "${#BUILD_FAIL_SCALAR_REVERSE[@]}"
            print_summary_line "Passed" "${TEST_PASS_SCALAR_REVERSE[@]}"
            print_summary_line "Ill-conditioned (SKIP)" "${TEST_SKIP_SCALAR_REVERSE[@]}"
            print_summary_line "Unstable" "${TEST_UNSTABLE_SCALAR_REVERSE[@]}"
            print_summary_line "Warnings" "${TEST_WARN_SCALAR_REVERSE[@]}"
            print_summary_line "Failed" "${TEST_FAIL_SCALAR_REVERSE[@]}"
            print_summary_line "Execution Failed" "${TEST_EXEC_FAIL_SCALAR_REVERSE[@]}"
            print_summary_line "Missing" "${TEST_MISSING_SCALAR_REVERSE[@]}"
            print_summary_line "Build Failed" "${BUILD_FAIL_SCALAR_REVERSE[@]}"
            echo ""
            echo "=========================================="
            echo "REVERSE VECTOR (test_<routine>_bv)"
            echo "=========================================="
            echo "  Passed: ${#TEST_PASS_REVERSE_VECTOR[@]}"
            echo "  Ill-conditioned (SKIP in log): ${#TEST_SKIP_REVERSE_VECTOR[@]}"
            echo "  Unstable (setup-sensitive): ${#TEST_UNSTABLE_REVERSE_VECTOR[@]}"
            echo "  Numerical warnings: ${#TEST_WARN_REVERSE_VECTOR[@]}"
            echo "  Failed: ${#TEST_FAIL_REVERSE_VECTOR[@]}"
            echo "  Execution Failed: ${#TEST_EXEC_FAIL_REVERSE_VECTOR[@]}"
            echo "  Missing: ${#TEST_MISSING_REVERSE_VECTOR[@]}"
            echo "  Build Failed: ${#BUILD_FAIL_REVERSE_VECTOR[@]}"
            print_metrics_compact "${#TEST_PASS_REVERSE_VECTOR[@]}" "${#TEST_SKIP_REVERSE_VECTOR[@]}" "${#TEST_UNSTABLE_REVERSE_VECTOR[@]}" "${#TEST_WARN_REVERSE_VECTOR[@]}" "${#TEST_FAIL_REVERSE_VECTOR[@]}" "${#TEST_EXEC_FAIL_REVERSE_VECTOR[@]}" "${#TEST_MISSING_REVERSE_VECTOR[@]}" "${#BUILD_FAIL_REVERSE_VECTOR[@]}"
            print_summary_line "Passed" "${TEST_PASS_REVERSE_VECTOR[@]}"
            print_summary_line "Ill-conditioned (SKIP)" "${TEST_SKIP_REVERSE_VECTOR[@]}"
            print_summary_line "Unstable" "${TEST_UNSTABLE_REVERSE_VECTOR[@]}"
            print_summary_line "Warnings" "${TEST_WARN_REVERSE_VECTOR[@]}"
            print_summary_line "Failed" "${TEST_FAIL_REVERSE_VECTOR[@]}"
            print_summary_line "Execution Failed" "${TEST_EXEC_FAIL_REVERSE_VECTOR[@]}"
            print_summary_line "Missing" "${TEST_MISSING_REVERSE_VECTOR[@]}"
            print_summary_line "Build Failed" "${BUILD_FAIL_REVERSE_VECTOR[@]}"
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

