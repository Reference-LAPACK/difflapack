!  Shared strict checks for linear-solve test drivers: SPD / factorization / rcond floors.
module lapack_linear_test_helpers
  implicit none
  private

  ! Minimum acceptable reciprocal condition estimate (1-norm) for general solves.
  double precision, parameter :: strict_rcond_gen = 1.0d-8
  ! Slightly easier floor for band (same order as dense for our sizes).
  double precision, parameter :: strict_rcond_band = 1.0d-8
  ! Single-precision complex (*GE/C) *CON estimates are much coarser than double — use a mild floor.
  real, parameter :: strict_rcond_gen_c = 1.0e-10
  real, parameter :: strict_rcond_band_c = 1.0e-10
  ! *GTCON / *PTCON / *TRCON often underestimate vs true cond; keep low floors so strict
  ! matrix sampling does not exhaust attempts. Single complex *CON is coarser than double.
  double precision, parameter :: strict_rcond_tridiag = 1.0d-12
  real, parameter :: strict_rcond_tridiag_s = 1.0e-10
  real, parameter :: strict_rcond_tridiag_c = 1.0e-8

  public :: strict_rcond_gen
  public :: strict_rcond_band
  public :: lapack_strict_check_dgesv
  public :: lapack_strict_check_dgbsv
  public :: lapack_strict_check_dgtsv
  public :: lapack_strict_check_dposv
  public :: lapack_strict_check_dpbsv
  public :: lapack_strict_check_dptsv
  public :: lapack_strict_check_dppsv
  public :: lapack_strict_check_dsysv
  public :: lapack_strict_check_dsytrf
  public :: lapack_strict_check_dsytri
  public :: lapack_strict_check_dspsv
  public :: lapack_strict_check_dgesvx
  public :: lapack_strict_check_dgetrf
  public :: lapack_strict_check_dgetri
  public :: lapack_strict_check_sgetrf
  public :: lapack_strict_check_sgetri
  public :: lapack_strict_check_spotrf
  public :: lapack_strict_check_spotri
  public :: lapack_strict_check_cgetrf
  public :: lapack_strict_check_cgetri
  public :: lapack_strict_check_cpotrf
  public :: lapack_strict_check_cpotri
  public :: lapack_strict_check_zgetrf
  public :: lapack_strict_check_zgetri
  public :: lapack_strict_check_zpotrf
  public :: lapack_strict_check_zpotri
  public :: lapack_strict_check_dtrtrs
  public :: lapack_strict_check_dgbsvx
  public :: lapack_strict_check_dgtsvx
  public :: lapack_strict_check_dposvx
  public :: lapack_strict_check_dppsvx
  public :: lapack_strict_check_dpbsvx
  public :: lapack_strict_check_dptsvx
  public :: lapack_strict_check_dsysvx
  public :: lapack_strict_check_dspsvx
  public :: lapack_strict_check_sgesv
  public :: lapack_strict_check_sgbsv
  public :: lapack_strict_check_sgtsv
  public :: lapack_strict_check_sposv
  public :: lapack_strict_check_spbsv
  public :: lapack_strict_check_sptsv
  public :: lapack_strict_check_sppsv
  public :: lapack_strict_check_ssysv
  public :: lapack_strict_check_sspsv
  public :: lapack_strict_check_sgesvx
  public :: lapack_strict_check_sgbsvx
  public :: lapack_strict_check_sgtsvx
  public :: lapack_strict_check_sposvx
  public :: lapack_strict_check_sppsvx
  public :: lapack_strict_check_spbsvx
  public :: lapack_strict_check_sptsvx
  public :: lapack_strict_check_ssysvx
  public :: lapack_strict_check_sspsvx
  public :: lapack_strict_check_strtrs
  public :: lapack_strict_check_zgesv
  public :: lapack_strict_check_zgbsv
  public :: lapack_strict_check_zgtsv
  public :: lapack_strict_check_zposv
  public :: lapack_strict_check_zpbsv
  public :: lapack_strict_check_zptsv
  public :: lapack_strict_check_zppsv
  public :: lapack_strict_check_zhesv
  public :: lapack_strict_check_zhpsv
  public :: lapack_strict_check_zsysv
  public :: lapack_strict_check_zspsv
  public :: lapack_strict_check_zgesvx
  public :: lapack_strict_check_zgbsvx
  public :: lapack_strict_check_zgtsvx
  public :: lapack_strict_check_zposvx
  public :: lapack_strict_check_zppsvx
  public :: lapack_strict_check_zpbsvx
  public :: lapack_strict_check_zptsvx
  public :: lapack_strict_check_zhesvx
  public :: lapack_strict_check_zsysvx
  public :: lapack_strict_check_zhpsvx
  public :: lapack_strict_check_zspsvx
  public :: lapack_strict_check_ztrtrs
  public :: lapack_strict_check_cgesv
  public :: lapack_strict_check_cgbsv
  public :: lapack_strict_check_cgtsv
  public :: lapack_strict_check_cposv
  public :: lapack_strict_check_cpbsv
  public :: lapack_strict_check_cptsv
  public :: lapack_strict_check_cppsv
  public :: lapack_strict_check_chesv
  public :: lapack_strict_check_chpsv
  public :: lapack_strict_check_csysv
  public :: lapack_strict_check_cspsv
  public :: lapack_strict_check_cgesvx
  public :: lapack_strict_check_cgbsvx
  public :: lapack_strict_check_cgtsvx
  public :: lapack_strict_check_cposvx
  public :: lapack_strict_check_cppsvx
  public :: lapack_strict_check_cpbsvx
  public :: lapack_strict_check_cptsvx
  public :: lapack_strict_check_chesvx
  public :: lapack_strict_check_csysvx
  public :: lapack_strict_check_chpsvx
  public :: lapack_strict_check_cspsvx
  public :: lapack_strict_check_ctrtrs
  public :: lapack_strict_check_ssytrf
  public :: lapack_strict_check_ssytri
  public :: lapack_strict_check_csytrf
  public :: lapack_strict_check_csytri
  public :: lapack_strict_check_zsytrf
  public :: lapack_strict_check_zsytri
  public :: lapack_strict_check_zhetrf
  public :: lapack_strict_check_zhetri
  public :: lapack_strict_check_chetrf
  public :: lapack_strict_check_chetri

contains

  logical function lapack_strict_check_dgesv(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: af(lda, n), work(4 * n)
    integer :: ipiv(n), iwork(n), info
    double precision :: anorm, rcond
    double precision, external :: dlange

    lapack_strict_check_dgesv = .false.
    if (n <= 0) return

    anorm = dlange('1', n, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call dgetrf(n, n, af, lda, ipiv, info)
    if (info /= 0) return

    call dgecon('1', n, af, lda, anorm, rcond, work, iwork, info)
    lapack_strict_check_dgesv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dgesv


  logical function lapack_strict_check_dgetrf(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)
    lapack_strict_check_dgetrf = lapack_strict_check_dgesv(n, a, lda)
  end function lapack_strict_check_dgetrf


  logical function lapack_strict_check_dgetri(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)
    lapack_strict_check_dgetri = lapack_strict_check_dgesv(n, a, lda)
  end function lapack_strict_check_dgetri


  logical function lapack_strict_check_sgetrf(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_sgetrf = lapack_strict_check_sgesv(n, a, lda)
  end function lapack_strict_check_sgetrf


  logical function lapack_strict_check_sgetri(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_sgetri = lapack_strict_check_sgesv(n, a, lda)
  end function lapack_strict_check_sgetri


  logical function lapack_strict_check_cgetrf(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cgetrf = lapack_strict_check_cgesv(n, a, lda)
  end function lapack_strict_check_cgetrf


  logical function lapack_strict_check_cgetri(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cgetri = lapack_strict_check_cgesv(n, a, lda)
  end function lapack_strict_check_cgetri


  logical function lapack_strict_check_zgetrf(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zgetrf = lapack_strict_check_zgesv(n, a, lda)
  end function lapack_strict_check_zgetrf


  logical function lapack_strict_check_zgetri(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zgetri = lapack_strict_check_zgesv(n, a, lda)
  end function lapack_strict_check_zgetri


  logical function lapack_strict_check_dtrtrs(uplo, diag, n, a, lda)
    character(len=1), intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: af(lda, n), work(3 * n), rcond
    integer :: iwork(n), info

    lapack_strict_check_dtrtrs = .false.
    if (n <= 0) return

    af(1:lda, 1:n) = a(1:lda, 1:n)
    call dtrcon('1', uplo, diag, n, af, lda, rcond, work, iwork, info)
    lapack_strict_check_dtrtrs = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_dtrtrs


  logical function lapack_strict_check_dgbsv(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    double precision, intent(in) :: ab(ldab, n)

    double precision :: abf(ldab, n), work(max(3 * n, 1))
    integer :: ipiv(n), iwork(n), info
    double precision :: anorm, rcond
    double precision, external :: dlangb

    lapack_strict_check_dgbsv = .false.
    if (n <= 0) return

    anorm = dlangb('1', n, kl, ku, ab, ldab, work)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call dgbtrf(n, n, kl, ku, abf, ldab, ipiv, info)
    if (info /= 0) return

    call dgbcon('1', n, kl, ku, abf, ldab, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_dgbsv = (info == 0 .and. rcond >= strict_rcond_band)
  end function lapack_strict_check_dgbsv


  logical function lapack_strict_check_dgtsv(n, dl, d, du)
    integer, intent(in) :: n
    double precision, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))

    double precision :: dlw(max(1, n - 1)), dw(n), duw(max(1, n - 1))
    double precision :: du2(max(1, n - 2)), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    double precision :: anorm, rcond
    double precision, external :: dlangt

    lapack_strict_check_dgtsv = .false.
    if (n <= 0) return

    anorm = dlangt('1', n, dl, d, du)
    if (n == 1) then
      dlw = 0.0d0
      duw = 0.0d0
    else
      dlw(1:n - 1) = dl(1:n - 1)
      duw(1:n - 1) = du(1:n - 1)
    end if
    dw(1:n) = d(1:n)
    call dgttrf(n, dlw, dw, duw, du2, ipiv, info)
    if (info /= 0) return

    call dgtcon('1', n, dlw, dw, duw, du2, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_dgtsv = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_dgtsv


  logical function lapack_strict_check_dposv(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: ac(lda, n), work(3 * n)
    integer :: iwork(n), info
    double precision :: anorm, rcond
    character(1), parameter :: uplo = 'L'
    double precision, external :: dlansy

    lapack_strict_check_dposv = .false.
    if (n <= 0) return

    anorm = dlansy('1', uplo, n, a, lda, work)
    ac(1:lda, 1:n) = a(1:lda, 1:n)
    call dpotrf(uplo, n, ac, lda, info)
    if (info /= 0) return

    call dpocon(uplo, n, ac, lda, anorm, rcond, work, iwork, info)
    lapack_strict_check_dposv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dposv


  logical function lapack_strict_check_dpbsv(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    double precision, intent(in) :: ab(ldab, n)

    double precision :: abf(ldab, n), work(max(3 * n, 1))
    integer :: iwork(n), info
    double precision :: anorm, rcond
    double precision, external :: dlansb

    lapack_strict_check_dpbsv = .false.
    if (n <= 0) return

    anorm = dlansb('1', uplo, n, kd, ab, ldab, work)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call dpbtrf(uplo, n, kd, abf, ldab, info)
    if (info /= 0) return

    call dpbcon(uplo, n, kd, abf, ldab, anorm, rcond, work, iwork, info)
    lapack_strict_check_dpbsv = (info == 0 .and. rcond >= strict_rcond_band)
  end function lapack_strict_check_dpbsv


  logical function lapack_strict_check_dptsv(n, d, e)
    integer, intent(in) :: n
    double precision, intent(in) :: d(n)
    double precision, intent(in) :: e(max(1, n - 1))

    double precision :: df(n), ef(max(1, n - 1)), work(n)
    integer :: info
    double precision :: anorm, rcond
    double precision, external :: dlanst

    lapack_strict_check_dptsv = .false.
    if (n <= 0) return

    anorm = dlanst('1', n, d, e)
    df(1:n) = d(1:n)
    if (n > 1) ef(1:n - 1) = e(1:n - 1)
    call dpttrf(n, df, ef, info)
    if (info /= 0) return

    call dptcon(n, df, ef, anorm, rcond, work, info)
    lapack_strict_check_dptsv = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_dptsv


  logical function lapack_strict_check_dppsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    double precision, intent(in) :: ap(*)

    integer :: npack, info
    double precision :: anorm, rcond
    double precision :: apf(n*(n + 1)/2), work(max(3*n, 1))
    integer :: iwork(n)
    double precision, external :: dlansp

    lapack_strict_check_dppsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = dlansp('1', uplo, n, ap, work)
    apf(1:npack) = ap(1:npack)
    call dpptrf(uplo, n, apf, info)
    if (info /= 0) then
      return
    end if
    call dppcon(uplo, n, apf, anorm, rcond, work, iwork, info)
    lapack_strict_check_dppsv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dppsv


  logical function lapack_strict_check_dsysv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), info
    double precision :: wf(64*max(1, n))
    double precision :: anorm, rcond
    double precision, external :: dlansy

    lapack_strict_check_dsysv = .false.
    if (n <= 0) return

    anorm = dlansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call dsytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return

    call dsycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_dsysv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dsysv


  logical function lapack_strict_check_dsytrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), k, info
    double precision :: wf(64*max(1, n))
    double precision :: anorm, rcond
    double precision, external :: dlansy

    lapack_strict_check_dsytrf = .false.
    if (n <= 0) return

    anorm = dlansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call dsytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call dsycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_dsytrf = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dsytrf


  logical function lapack_strict_check_dsytri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)

    double precision :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), k, info, info_inv
    double precision :: wf(64*max(1, n)), wtri(n)
    double precision :: anorm, rcond
    double precision, external :: dlansy

    lapack_strict_check_dsytri = .false.
    if (n <= 0) return

    anorm = dlansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call dsytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call dsycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    if (info /= 0 .or. rcond < strict_rcond_gen) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call dsytri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_dsytri = (info_inv == 0)
  end function lapack_strict_check_dsytri


  logical function lapack_strict_check_dspsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    double precision, intent(in) :: ap(*)

    integer :: npack, info
    double precision :: anorm, rcond
    double precision :: apf(n*(n + 1)/2), work(max(2*n, 1))
    integer :: ipiv_loc(n), iwork(n)
    double precision, external :: dlansp

    lapack_strict_check_dspsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = dlansp('1', uplo, n, ap, work)
    apf(1:npack) = ap(1:npack)
    call dsptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call dspcon(uplo, n, apf, ipiv_loc, anorm, rcond, work, iwork, info)
    lapack_strict_check_dspsv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_dspsv


  ! --- Double *SVX expert drivers (same matrix geometry as *SV; FACT='N', no equilibration in tests). ---

  logical function lapack_strict_check_dgesvx(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)
    lapack_strict_check_dgesvx = lapack_strict_check_dgesv(n, a, lda)
  end function lapack_strict_check_dgesvx


  logical function lapack_strict_check_dgbsvx(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    double precision, intent(in) :: ab(ldab, n)
    lapack_strict_check_dgbsvx = lapack_strict_check_dgbsv(n, kl, ku, ab, ldab)
  end function lapack_strict_check_dgbsvx


  logical function lapack_strict_check_dgtsvx(n, dl, d, du)
    integer, intent(in) :: n
    double precision, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))
    lapack_strict_check_dgtsvx = lapack_strict_check_dgtsv(n, dl, d, du)
  end function lapack_strict_check_dgtsvx


  logical function lapack_strict_check_dposvx(n, a, lda)
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)
    lapack_strict_check_dposvx = lapack_strict_check_dposv(n, a, lda)
  end function lapack_strict_check_dposvx


  logical function lapack_strict_check_dppsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    double precision, intent(in) :: ap(*)
    lapack_strict_check_dppsvx = lapack_strict_check_dppsv(uplo, n, ap)
  end function lapack_strict_check_dppsvx


  logical function lapack_strict_check_dpbsvx(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    double precision, intent(in) :: ab(ldab, n)
    lapack_strict_check_dpbsvx = lapack_strict_check_dpbsv(uplo, n, kd, ab, ldab)
  end function lapack_strict_check_dpbsvx


  logical function lapack_strict_check_dptsvx(n, d, e)
    integer, intent(in) :: n
    double precision, intent(in) :: d(n)
    double precision, intent(in) :: e(max(1, n - 1))
    lapack_strict_check_dptsvx = lapack_strict_check_dptsv(n, d, e)
  end function lapack_strict_check_dptsvx


  logical function lapack_strict_check_dsysvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    double precision, intent(in) :: a(lda, n)
    lapack_strict_check_dsysvx = lapack_strict_check_dsysv(uplo, n, a, lda)
  end function lapack_strict_check_dsysvx


  logical function lapack_strict_check_dspsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    double precision, intent(in) :: ap(*)
    lapack_strict_check_dspsvx = lapack_strict_check_dspsv(uplo, n, ap)
  end function lapack_strict_check_dspsvx


  ! --- Single *SVX expert drivers (same matrix geometry as *SV). ---

  logical function lapack_strict_check_sgesvx(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_sgesvx = lapack_strict_check_sgesv(n, a, lda)
  end function lapack_strict_check_sgesvx


  logical function lapack_strict_check_sgbsvx(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    real, intent(in) :: ab(ldab, n)
    lapack_strict_check_sgbsvx = lapack_strict_check_sgbsv(n, kl, ku, ab, ldab)
  end function lapack_strict_check_sgbsvx


  logical function lapack_strict_check_sgtsvx(n, dl, d, du)
    integer, intent(in) :: n
    real, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))
    lapack_strict_check_sgtsvx = lapack_strict_check_sgtsv(n, dl, d, du)
  end function lapack_strict_check_sgtsvx


  logical function lapack_strict_check_sposvx(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_sposvx = lapack_strict_check_sposv(n, a, lda)
  end function lapack_strict_check_sposvx


  logical function lapack_strict_check_sppsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    real, intent(in) :: ap(*)
    lapack_strict_check_sppsvx = lapack_strict_check_sppsv(uplo, n, ap)
  end function lapack_strict_check_sppsvx


  logical function lapack_strict_check_spbsvx(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    real, intent(in) :: ab(ldab, n)
    lapack_strict_check_spbsvx = lapack_strict_check_spbsv(uplo, n, kd, ab, ldab)
  end function lapack_strict_check_spbsvx


  logical function lapack_strict_check_sptsvx(n, d, e)
    integer, intent(in) :: n
    real, intent(in) :: d(n)
    real, intent(in) :: e(max(1, n - 1))
    lapack_strict_check_sptsvx = lapack_strict_check_sptsv(n, d, e)
  end function lapack_strict_check_sptsvx


  logical function lapack_strict_check_ssysvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_ssysvx = lapack_strict_check_ssysv(uplo, n, a, lda)
  end function lapack_strict_check_ssysvx


  logical function lapack_strict_check_sspsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    real, intent(in) :: ap(*)
    lapack_strict_check_sspsvx = lapack_strict_check_sspsv(uplo, n, ap)
  end function lapack_strict_check_sspsvx


  ! --- Single precision (same rcond floors, S* LAPACK) ---

  logical function lapack_strict_check_sgesv(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: af(lda, n), work(4 * n)
    integer :: ipiv(n), iwork(n), info
    real :: anorm, rcond
    real, external :: slange

    lapack_strict_check_sgesv = .false.
    if (n <= 0) return

    anorm = slange('1', n, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call sgetrf(n, n, af, lda, ipiv, info)
    if (info /= 0) return

    call sgecon('1', n, af, lda, anorm, rcond, work, iwork, info)
    lapack_strict_check_sgesv = (info == 0 .and. rcond >= real(strict_rcond_gen))
  end function lapack_strict_check_sgesv


  logical function lapack_strict_check_strtrs(uplo, diag, n, a, lda)
    character(len=1), intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: af(lda, n), work(3 * n), rcond
    integer :: iwork(n), info

    lapack_strict_check_strtrs = .false.
    if (n <= 0) return

    af(1:lda, 1:n) = a(1:lda, 1:n)
    call strcon('1', uplo, diag, n, af, lda, rcond, work, iwork, info)
    ! STRCON in single precision can underestimate rcond; use a practical floor so
    ! FD-based derivative checks are stable.
    lapack_strict_check_strtrs = (info == 0 .and. rcond >= 1.0e-12)
  end function lapack_strict_check_strtrs


  logical function lapack_strict_check_sgbsv(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    real, intent(in) :: ab(ldab, n)

    real :: abf(ldab, n), work(max(3 * n, 1))
    integer :: ipiv(n), iwork(n), info
    real :: anorm, rcond
    real, external :: slangb

    lapack_strict_check_sgbsv = .false.
    if (n <= 0) return

    anorm = slangb('1', n, kl, ku, ab, ldab, work)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call sgbtrf(n, n, kl, ku, abf, ldab, ipiv, info)
    if (info /= 0) return

    call sgbcon('1', n, kl, ku, abf, ldab, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_sgbsv = (info == 0 .and. rcond >= real(strict_rcond_band))
  end function lapack_strict_check_sgbsv


  logical function lapack_strict_check_sgtsv(n, dl, d, du)
    integer, intent(in) :: n
    real, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))

    real :: dlw(max(1, n - 1)), dw(n), duw(max(1, n - 1))
    real :: du2(max(1, n - 2)), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    real :: anorm, rcond
    real, external :: slangt

    lapack_strict_check_sgtsv = .false.
    if (n <= 0) return

    anorm = slangt('1', n, dl, d, du)
    if (n == 1) then
      dlw = 0.0e0
      duw = 0.0e0
    else
      dlw(1:n - 1) = dl(1:n - 1)
      duw(1:n - 1) = du(1:n - 1)
    end if
    dw(1:n) = d(1:n)
    call sgttrf(n, dlw, dw, duw, du2, ipiv, info)
    if (info /= 0) return

    call sgtcon('1', n, dlw, dw, duw, du2, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_sgtsv = (info == 0 .and. rcond >= strict_rcond_tridiag_s)
  end function lapack_strict_check_sgtsv


  logical function lapack_strict_check_sposv(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: ac(lda, n), work(3 * n)
    integer :: iwork(n), info
    real :: anorm, rcond
    character(1), parameter :: uplo = 'L'
    real, external :: slansy

    lapack_strict_check_sposv = .false.
    if (n <= 0) return

    anorm = slansy('1', uplo, n, a, lda, work)
    ac(1:lda, 1:n) = a(1:lda, 1:n)
    call spotrf(uplo, n, ac, lda, info)
    if (info /= 0) return

    call spocon(uplo, n, ac, lda, anorm, rcond, work, iwork, info)
    lapack_strict_check_sposv = (info == 0 .and. rcond >= real(strict_rcond_gen))
  end function lapack_strict_check_sposv


  logical function lapack_strict_check_spotrf(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_spotrf = lapack_strict_check_sposv(n, a, lda)
  end function lapack_strict_check_spotrf


  logical function lapack_strict_check_spotri(n, a, lda)
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)
    lapack_strict_check_spotri = lapack_strict_check_sposv(n, a, lda)
  end function lapack_strict_check_spotri


  logical function lapack_strict_check_spbsv(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    real, intent(in) :: ab(ldab, n)

    real :: abf(ldab, n), work(max(3 * n, 1))
    integer :: iwork(n), info
    real :: anorm, rcond
    real, external :: slansb

    lapack_strict_check_spbsv = .false.
    if (n <= 0) return

    anorm = slansb('1', uplo, n, kd, ab, ldab, work)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call spbtrf(uplo, n, kd, abf, ldab, info)
    if (info /= 0) return

    call spbcon(uplo, n, kd, abf, ldab, anorm, rcond, work, iwork, info)
    lapack_strict_check_spbsv = (info == 0 .and. rcond >= real(strict_rcond_band))
  end function lapack_strict_check_spbsv


  logical function lapack_strict_check_sptsv(n, d, e)
    integer, intent(in) :: n
    real, intent(in) :: d(n)
    real, intent(in) :: e(max(1, n - 1))

    real :: df(n), ef(max(1, n - 1)), work(n)
    integer :: info
    real :: anorm, rcond
    real, external :: slanst

    lapack_strict_check_sptsv = .false.
    if (n <= 0) return

    anorm = slanst('1', n, d, e)
    df(1:n) = d(1:n)
    if (n > 1) ef(1:n - 1) = e(1:n - 1)
    call spttrf(n, df, ef, info)
    if (info /= 0) return

    call sptcon(n, df, ef, anorm, rcond, work, info)
    lapack_strict_check_sptsv = (info == 0 .and. rcond >= strict_rcond_tridiag_s)
  end function lapack_strict_check_sptsv


  logical function lapack_strict_check_sppsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    real, intent(in) :: ap(*)

    integer :: npack, info
    real :: anorm, rcond
    real :: apf(n*(n + 1)/2), work(max(3*n, 1))
    integer :: iwork(n)
    real, external :: slansp

    lapack_strict_check_sppsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = slansp('1', uplo, n, ap, work)
    apf(1:npack) = ap(1:npack)
    call spptrf(uplo, n, apf, info)
    if (info /= 0) then
      return
    end if
    call sppcon(uplo, n, apf, anorm, rcond, work, iwork, info)
    lapack_strict_check_sppsv = (info == 0 .and. rcond >= real(strict_rcond_gen))
  end function lapack_strict_check_sppsv


  logical function lapack_strict_check_ssysv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), info
    real :: wf(64*max(1, n))
    real :: anorm, rcond
    real, external :: slansy

    lapack_strict_check_ssysv = .false.
    if (n <= 0) return

    anorm = slansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call ssytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return

    call ssycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_ssysv = (info == 0 .and. rcond >= real(strict_rcond_gen))
  end function lapack_strict_check_ssysv


  logical function lapack_strict_check_sspsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    real, intent(in) :: ap(*)

    integer :: npack, info
    real :: anorm, rcond
    real :: apf(n*(n + 1)/2), work(max(2*n, 1))
    integer :: ipiv_loc(n), iwork(n)
    real, external :: slansp

    lapack_strict_check_sspsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = slansp('1', uplo, n, ap, work)
    apf(1:npack) = ap(1:npack)
    call ssptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call sspcon(uplo, n, apf, ipiv_loc, anorm, rcond, work, iwork, info)
    lapack_strict_check_sspsv = (info == 0 .and. rcond >= real(strict_rcond_gen))
  end function lapack_strict_check_sspsv


  ! --- Double complex Z* simple solvers (Hermitian uses *HE* / *HP* LAPACK). ---

  logical function lapack_strict_check_zgesv(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), work(2 * n)
    integer :: ipiv(n), info
    double precision :: anorm, rcond, rwork(2 * n), workn(max(1, n))
    double precision, external :: zlange

    lapack_strict_check_zgesv = .false.
    if (n <= 0) return

    anorm = zlange('1', n, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zgetrf(n, n, af, lda, ipiv, info)
    if (info /= 0) return

    call zgecon('1', n, af, lda, anorm, rcond, work, rwork, info)
    lapack_strict_check_zgesv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zgesv


  logical function lapack_strict_check_ztrtrs(uplo, diag, n, a, lda)
    character(len=1), intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), work(2 * n)
    double precision :: rwork(n), rcond
    integer :: info

    lapack_strict_check_ztrtrs = .false.
    if (n <= 0) return

    af(1:lda, 1:n) = a(1:lda, 1:n)
    call ztrcon('1', uplo, diag, n, af, lda, rcond, work, rwork, info)
    lapack_strict_check_ztrtrs = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_ztrtrs


  logical function lapack_strict_check_zgbsv(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    complex*16, intent(in) :: ab(ldab, n)

    complex*16 :: abf(ldab, n), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    double precision :: anorm, rcond, rwork(2 * n), workn(max(1, n))
    double precision, external :: zlangb

    lapack_strict_check_zgbsv = .false.
    if (n <= 0) return

    anorm = zlangb('1', n, kl, ku, ab, ldab, workn)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call zgbtrf(n, n, kl, ku, abf, ldab, ipiv, info)
    if (info /= 0) return

    call zgbcon('1', n, kl, ku, abf, ldab, ipiv, anorm, rcond, work, rwork, iwork, info)
    lapack_strict_check_zgbsv = (info == 0 .and. rcond >= strict_rcond_band)
  end function lapack_strict_check_zgbsv


  logical function lapack_strict_check_zgtsv(n, dl, d, du)
    integer, intent(in) :: n
    complex*16, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))

    complex*16 :: dlw(max(1, n - 1)), dw(n), duw(max(1, n - 1))
    complex*16 :: du2(max(1, n - 2)), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    double precision :: anorm, rcond, rwork(2 * n)
    double precision, external :: zlangt

    lapack_strict_check_zgtsv = .false.
    if (n <= 0) return

    anorm = zlangt('1', n, dl, d, du)
    if (n == 1) then
      dlw = (0.0d0, 0.0d0)
      duw = (0.0d0, 0.0d0)
    else
      dlw(1:n - 1) = dl(1:n - 1)
      duw(1:n - 1) = du(1:n - 1)
    end if
    dw(1:n) = d(1:n)
    call zgttrf(n, dlw, dw, duw, du2, ipiv, info)
    if (info /= 0) return

    call zgtcon('1', n, dlw, dw, duw, du2, ipiv, anorm, rcond, work, rwork, iwork, info)
    lapack_strict_check_zgtsv = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_zgtsv


  logical function lapack_strict_check_zposv(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: ac(lda, n), work(2 * n)
    integer :: iwork(n), info
    double precision :: workn(max(1, n)), anorm, rcond
    character(1), parameter :: uplo = 'L'
    double precision, external :: zlanhe

    lapack_strict_check_zposv = .false.
    if (n <= 0) return

    anorm = zlanhe('1', uplo, n, a, lda, workn)
    ac(1:lda, 1:n) = a(1:lda, 1:n)
    call zpotrf(uplo, n, ac, lda, info)
    if (info /= 0) return

    call zpocon(uplo, n, ac, lda, anorm, rcond, work, workn, info)
    lapack_strict_check_zposv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zposv


  logical function lapack_strict_check_zpotrf(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zpotrf = lapack_strict_check_zposv(n, a, lda)
  end function lapack_strict_check_zpotrf


  logical function lapack_strict_check_zpotri(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zpotri = lapack_strict_check_zposv(n, a, lda)
  end function lapack_strict_check_zpotri


  logical function lapack_strict_check_zpbsv(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    complex*16, intent(in) :: ab(ldab, n)

    complex*16 :: abf(ldab, n), work(2 * n)
    integer :: iwork(n), info
    double precision :: workn(max(1, n)), anorm, rcond, rwork(2 * n)
    double precision, external :: zlanhb

    lapack_strict_check_zpbsv = .false.
    if (n <= 0) return

    anorm = zlanhb('1', uplo, n, kd, ab, ldab, workn)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call zpbtrf(uplo, n, kd, abf, ldab, info)
    if (info /= 0) return

    call zpbcon(uplo, n, kd, abf, ldab, anorm, rcond, work, rwork, info)
    lapack_strict_check_zpbsv = (info == 0 .and. rcond >= strict_rcond_band)
  end function lapack_strict_check_zpbsv


  logical function lapack_strict_check_zptsv(n, d, e)
    integer, intent(in) :: n
    double precision, intent(in) :: d(n)
    complex*16, intent(in) :: e(max(1, n - 1))

    double precision :: df(n)
    complex*16 :: ef(max(1, n - 1))
    double precision :: rwork(n)
    integer :: info
    double precision :: anorm, rcond
    double precision, external :: zlanht

    lapack_strict_check_zptsv = .false.
    if (n <= 0) return

    anorm = zlanht('1', n, d, e)
    df(1:n) = d(1:n)
    if (n > 1) ef(1:n - 1) = e(1:n - 1)
    call zpttrf(n, df, ef, info)
    if (info /= 0) return

    call zptcon(n, df, ef, anorm, rcond, rwork, info)
    lapack_strict_check_zptsv = (info == 0 .and. rcond >= strict_rcond_tridiag)
  end function lapack_strict_check_zptsv


  logical function lapack_strict_check_zppsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)

    integer :: npack, info
    double precision :: anorm, rcond
    double precision :: workn(max(1, n)), rwork(max(1, n))
    complex*16 :: apf(n*(n + 1)/2), work(max(2*n, 1))
    double precision, external :: zlanhp

    lapack_strict_check_zppsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = zlanhp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call zpptrf(uplo, n, apf, info)
    if (info /= 0) then
      return
    end if
    call zppcon(uplo, n, apf, anorm, rcond, work, rwork, info)
    lapack_strict_check_zppsv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zppsv


  logical function lapack_strict_check_zhesv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), zwork(2 * n)
    integer :: ipiv(n), iwork(n), info
    complex*16 :: wf(64*max(1, n))
    double precision :: workn(max(1, n)), rwork(n), anorm, rcond
    double precision, external :: zlanhe

    lapack_strict_check_zhesv = .false.
    if (n <= 0) return

    anorm = zlanhe('1', uplo, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zhetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return

    call zhecon(uplo, n, af, lda, ipiv, anorm, rcond, zwork, info)
    lapack_strict_check_zhesv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zhesv


  logical function lapack_strict_check_zhpsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)

    integer :: npack, info
    double precision :: anorm, rcond
    double precision :: workn(max(1, n)), rwork(n)
    complex*16 :: apf(n*(n + 1)/2), zwork(max(2*n, 1))
    integer :: ipiv_loc(n), iwork(n)
    double precision, external :: zlanhp

    lapack_strict_check_zhpsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = zlanhp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call zhptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call zhpcon(uplo, n, apf, ipiv_loc, anorm, rcond, zwork, rwork, info)
    lapack_strict_check_zhpsv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zhpsv


  logical function lapack_strict_check_zsysv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), zwork(2 * n)
    integer :: ipiv(n), info
    complex*16 :: wf(64 * max(1, n))
    double precision :: workn(max(1, n)), anorm, rcond
    double precision, external :: zlansy

    lapack_strict_check_zsysv = .false.
    if (n <= 0) return

    anorm = zlansy('1', uplo, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zsytrf(uplo, n, af, lda, ipiv, wf, 64 * max(1, n), info)
    if (info /= 0) return

    call zsycon(uplo, n, af, lda, ipiv, anorm, rcond, zwork, info)
    lapack_strict_check_zsysv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zsysv


  logical function lapack_strict_check_zspsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)

    integer :: npack, info
    double precision :: anorm, rcond
    double precision :: workn(max(1, n))
    complex*16 :: apf(n*(n + 1)/2), zwork(2 * n)
    integer :: ipiv_loc(n)
    double precision, external :: zlansp

    lapack_strict_check_zspsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = zlansp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call zsptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call zspcon(uplo, n, apf, ipiv_loc, anorm, rcond, zwork, info)
    lapack_strict_check_zspsv = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zspsv


  logical function lapack_strict_check_zgesvx(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zgesvx = lapack_strict_check_zgesv(n, a, lda)
  end function lapack_strict_check_zgesvx


  logical function lapack_strict_check_zgbsvx(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    complex*16, intent(in) :: ab(ldab, n)
    lapack_strict_check_zgbsvx = lapack_strict_check_zgbsv(n, kl, ku, ab, ldab)
  end function lapack_strict_check_zgbsvx


  logical function lapack_strict_check_zgtsvx(n, dl, d, du)
    integer, intent(in) :: n
    complex*16, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))
    lapack_strict_check_zgtsvx = lapack_strict_check_zgtsv(n, dl, d, du)
  end function lapack_strict_check_zgtsvx


  logical function lapack_strict_check_zposvx(n, a, lda)
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zposvx = lapack_strict_check_zposv(n, a, lda)
  end function lapack_strict_check_zposvx


  logical function lapack_strict_check_zppsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)
    lapack_strict_check_zppsvx = lapack_strict_check_zppsv(uplo, n, ap)
  end function lapack_strict_check_zppsvx


  logical function lapack_strict_check_zpbsvx(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    complex*16, intent(in) :: ab(ldab, n)
    lapack_strict_check_zpbsvx = lapack_strict_check_zpbsv(uplo, n, kd, ab, ldab)
  end function lapack_strict_check_zpbsvx


  logical function lapack_strict_check_zptsvx(n, d, e)
    integer, intent(in) :: n
    double precision, intent(in) :: d(n)
    complex*16, intent(in) :: e(max(1, n - 1))
    lapack_strict_check_zptsvx = lapack_strict_check_zptsv(n, d, e)
  end function lapack_strict_check_zptsvx


  logical function lapack_strict_check_zhesvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zhesvx = lapack_strict_check_zhesv(uplo, n, a, lda)
  end function lapack_strict_check_zhesvx


  logical function lapack_strict_check_zsysvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)
    lapack_strict_check_zsysvx = lapack_strict_check_zsysv(uplo, n, a, lda)
  end function lapack_strict_check_zsysvx


  logical function lapack_strict_check_zhpsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)
    lapack_strict_check_zhpsvx = lapack_strict_check_zhpsv(uplo, n, ap)
  end function lapack_strict_check_zhpsvx


  logical function lapack_strict_check_zspsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex*16, intent(in) :: ap(*)
    lapack_strict_check_zspsvx = lapack_strict_check_zspsv(uplo, n, ap)
  end function lapack_strict_check_zspsvx


  ! --- Single complex C* simple solvers (Hermitian uses *HE* / *HP* LAPACK). ---

  logical function lapack_strict_check_cgesv(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), work(2 * n)
    integer :: ipiv(n), info
    real :: anorm, rcond, rwork(2 * n), workn(max(1, n))
    real, external :: clange

    lapack_strict_check_cgesv = .false.
    if (n <= 0) return

    anorm = clange('1', n, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call cgetrf(n, n, af, lda, ipiv, info)
    if (info /= 0) return

    call cgecon('1', n, af, lda, anorm, rcond, work, rwork, info)
    lapack_strict_check_cgesv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_cgesv


  logical function lapack_strict_check_ctrtrs(uplo, diag, n, a, lda)
    character(len=1), intent(in) :: uplo, diag
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), work(2 * n)
    real :: rwork(n), rcond
    integer :: info

    lapack_strict_check_ctrtrs = .false.
    if (n <= 0) return

    af(1:lda, 1:n) = a(1:lda, 1:n)
    call ctrcon('1', uplo, diag, n, af, lda, rcond, work, rwork, info)
    lapack_strict_check_ctrtrs = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_ctrtrs


  logical function lapack_strict_check_cgbsv(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    complex, intent(in) :: ab(ldab, n)

    complex :: abf(ldab, n), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    real :: anorm, rcond, rwork(2 * n), workn(max(1, n))
    real, external :: clangb

    lapack_strict_check_cgbsv = .false.
    if (n <= 0) return

    anorm = clangb('1', n, kl, ku, ab, ldab, workn)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call cgbtrf(n, n, kl, ku, abf, ldab, ipiv, info)
    if (info /= 0) return

    call cgbcon('1', n, kl, ku, abf, ldab, ipiv, anorm, rcond, work, rwork, iwork, info)
    lapack_strict_check_cgbsv = (info == 0 .and. rcond >= strict_rcond_band_c)
  end function lapack_strict_check_cgbsv


  logical function lapack_strict_check_cgtsv(n, dl, d, du)
    integer, intent(in) :: n
    complex, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))

    complex :: dlw(max(1, n - 1)), dw(n), duw(max(1, n - 1))
    complex :: du2(max(1, n - 2)), work(2 * n)
    integer :: ipiv(n), iwork(n), info
    real :: anorm, rcond, rwork(2 * n)
    real, external :: clangt

    lapack_strict_check_cgtsv = .false.
    if (n <= 0) return

    anorm = clangt('1', n, dl, d, du)
    if (n == 1) then
      dlw = (0.0e0, 0.0e0)
      duw = (0.0e0, 0.0e0)
    else
      dlw(1:n - 1) = dl(1:n - 1)
      duw(1:n - 1) = du(1:n - 1)
    end if
    dw(1:n) = d(1:n)
    call cgttrf(n, dlw, dw, duw, du2, ipiv, info)
    if (info /= 0) return

    call cgtcon('1', n, dlw, dw, duw, du2, ipiv, anorm, rcond, work, rwork, iwork, info)
    lapack_strict_check_cgtsv = (info == 0 .and. rcond >= strict_rcond_tridiag_c)
  end function lapack_strict_check_cgtsv


  logical function lapack_strict_check_cposv(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: ac(lda, n), work(2 * n)
    integer :: iwork(n), info
    real :: workn(max(1, n)), anorm, rcond, rwork(2 * n)
    character(1), parameter :: uplo = 'L'
    real, external :: clanhe

    lapack_strict_check_cposv = .false.
    if (n <= 0) return

    anorm = clanhe('1', uplo, n, a, lda, workn)
    ac(1:lda, 1:n) = a(1:lda, 1:n)
    call cpotrf(uplo, n, ac, lda, info)
    if (info /= 0) return

    call cpocon(uplo, n, ac, lda, anorm, rcond, work, rwork, info)
    lapack_strict_check_cposv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_cposv


  logical function lapack_strict_check_cpotrf(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cpotrf = lapack_strict_check_cposv(n, a, lda)
  end function lapack_strict_check_cpotrf


  logical function lapack_strict_check_cpotri(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cpotri = lapack_strict_check_cposv(n, a, lda)
  end function lapack_strict_check_cpotri


  logical function lapack_strict_check_cpbsv(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    complex, intent(in) :: ab(ldab, n)

    complex :: abf(ldab, n), work(2 * n)
    integer :: iwork(n), info
    real :: workn(max(1, n)), anorm, rcond, rwork(2 * n)
    real, external :: clanhb

    lapack_strict_check_cpbsv = .false.
    if (n <= 0) return

    anorm = clanhb('1', uplo, n, kd, ab, ldab, workn)
    abf(1:ldab, 1:n) = ab(1:ldab, 1:n)
    call cpbtrf(uplo, n, kd, abf, ldab, info)
    if (info /= 0) return

    call cpbcon(uplo, n, kd, abf, ldab, anorm, rcond, work, rwork, info)
    lapack_strict_check_cpbsv = (info == 0 .and. rcond >= strict_rcond_band_c)
  end function lapack_strict_check_cpbsv


  logical function lapack_strict_check_cptsv(n, d, e)
    integer, intent(in) :: n
    real, intent(in) :: d(n)
    complex, intent(in) :: e(max(1, n - 1))

    real :: df(n)
    complex :: ef(max(1, n - 1))
    real :: rwork(n)
    integer :: info
    real :: anorm, rcond
    real, external :: clanht

    lapack_strict_check_cptsv = .false.
    if (n <= 0) return

    anorm = clanht('1', n, d, e)
    df(1:n) = d(1:n)
    if (n > 1) ef(1:n - 1) = e(1:n - 1)
    call cpttrf(n, df, ef, info)
    if (info /= 0) return

    call cptcon(n, df, ef, anorm, rcond, rwork, info)
    lapack_strict_check_cptsv = (info == 0 .and. rcond >= strict_rcond_tridiag_c)
  end function lapack_strict_check_cptsv


  logical function lapack_strict_check_cppsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)

    integer :: npack, info
    real :: anorm, rcond
    real :: workn(max(1, n)), rwork(max(1, n))
    complex :: apf(n*(n + 1)/2), work(max(2*n, 1))
    real, external :: clanhp

    lapack_strict_check_cppsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = clanhp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call cpptrf(uplo, n, apf, info)
    if (info /= 0) then
      return
    end if
    call cppcon(uplo, n, apf, anorm, rcond, work, rwork, info)
    lapack_strict_check_cppsv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_cppsv


  logical function lapack_strict_check_chesv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), zwork(2 * n)
    integer :: ipiv(n), iwork(n), info
    complex :: wf(64*max(1, n))
    real :: workn(max(1, n)), rwork(n), anorm, rcond
    real, external :: clanhe

    lapack_strict_check_chesv = .false.
    if (n <= 0) return

    anorm = clanhe('1', uplo, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call chetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return

    call checon(uplo, n, af, lda, ipiv, anorm, rcond, zwork, info)
    lapack_strict_check_chesv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_chesv


  logical function lapack_strict_check_chpsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)

    integer :: npack, info
    real :: anorm, rcond
    real :: workn(max(1, n)), rwork(n)
    complex :: apf(n*(n + 1)/2), zwork(max(2*n, 1))
    integer :: ipiv_loc(n), iwork(n)
    real, external :: clanhp

    lapack_strict_check_chpsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = clanhp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call chptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call chpcon(uplo, n, apf, ipiv_loc, anorm, rcond, zwork, rwork, info)
    lapack_strict_check_chpsv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_chpsv


  logical function lapack_strict_check_csysv(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), zwork(2 * n)
    integer :: ipiv(n), info
    complex :: wf(64 * max(1, n))
    real :: workn(max(1, n)), anorm, rcond
    real, external :: clansy

    lapack_strict_check_csysv = .false.
    if (n <= 0) return

    anorm = clansy('1', uplo, n, a, lda, workn)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call csytrf(uplo, n, af, lda, ipiv, wf, 64 * max(1, n), info)
    if (info /= 0) return

    call csycon(uplo, n, af, lda, ipiv, anorm, rcond, zwork, info)
    lapack_strict_check_csysv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_csysv


  logical function lapack_strict_check_cspsv(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)

    integer :: npack, info
    real :: anorm, rcond
    real :: workn(max(1, n))
    complex :: apf(n*(n + 1)/2), zwork(2 * n)
    integer :: ipiv_loc(n)
    real, external :: clansp

    lapack_strict_check_cspsv = .false.
    if (n <= 0) return
    npack = n*(n + 1)/2
    anorm = clansp('1', uplo, n, ap, workn)
    apf(1:npack) = ap(1:npack)
    call csptrf(uplo, n, apf, ipiv_loc, info)
    if (info /= 0) then
      return
    end if
    call cspcon(uplo, n, apf, ipiv_loc, anorm, rcond, zwork, info)
    lapack_strict_check_cspsv = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_cspsv


  logical function lapack_strict_check_cgesvx(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cgesvx = lapack_strict_check_cgesv(n, a, lda)
  end function lapack_strict_check_cgesvx


  logical function lapack_strict_check_cgbsvx(n, kl, ku, ab, ldab)
    integer, intent(in) :: n, kl, ku, ldab
    complex, intent(in) :: ab(ldab, n)
    lapack_strict_check_cgbsvx = lapack_strict_check_cgbsv(n, kl, ku, ab, ldab)
  end function lapack_strict_check_cgbsvx


  logical function lapack_strict_check_cgtsvx(n, dl, d, du)
    integer, intent(in) :: n
    complex, intent(in) :: dl(max(1, n - 1)), d(n), du(max(1, n - 1))
    lapack_strict_check_cgtsvx = lapack_strict_check_cgtsv(n, dl, d, du)
  end function lapack_strict_check_cgtsvx


  logical function lapack_strict_check_cposvx(n, a, lda)
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_cposvx = lapack_strict_check_cposv(n, a, lda)
  end function lapack_strict_check_cposvx


  logical function lapack_strict_check_cppsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)
    lapack_strict_check_cppsvx = lapack_strict_check_cppsv(uplo, n, ap)
  end function lapack_strict_check_cppsvx


  logical function lapack_strict_check_cpbsvx(uplo, n, kd, ab, ldab)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, kd, ldab
    complex, intent(in) :: ab(ldab, n)
    lapack_strict_check_cpbsvx = lapack_strict_check_cpbsv(uplo, n, kd, ab, ldab)
  end function lapack_strict_check_cpbsvx


  logical function lapack_strict_check_cptsvx(n, d, e)
    integer, intent(in) :: n
    real, intent(in) :: d(n)
    complex, intent(in) :: e(max(1, n - 1))
    lapack_strict_check_cptsvx = lapack_strict_check_cptsv(n, d, e)
  end function lapack_strict_check_cptsvx


  logical function lapack_strict_check_chesvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_chesvx = lapack_strict_check_chesv(uplo, n, a, lda)
  end function lapack_strict_check_chesvx


  logical function lapack_strict_check_csysvx(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)
    lapack_strict_check_csysvx = lapack_strict_check_csysv(uplo, n, a, lda)
  end function lapack_strict_check_csysvx


  logical function lapack_strict_check_chpsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)
    lapack_strict_check_chpsvx = lapack_strict_check_chpsv(uplo, n, ap)
  end function lapack_strict_check_chpsvx


  logical function lapack_strict_check_cspsvx(uplo, n, ap)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n
    complex, intent(in) :: ap(*)
    lapack_strict_check_cspsvx = lapack_strict_check_cspsv(uplo, n, ap)
  end function lapack_strict_check_cspsvx


  logical function lapack_strict_check_csytrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info
    complex :: wf(64*max(1, n))
    real :: rwork(max(3*n, 1))
    real :: anorm, rcond
    real, external :: clansy

    lapack_strict_check_csytrf = .false.
    if (n <= 0) return

    anorm = clansy('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call csytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call csycon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    lapack_strict_check_csytrf = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_csytrf


  logical function lapack_strict_check_csytri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info, info_inv
    complex :: wf(64*max(1, n)), wtri(n)
    real :: rwork(max(3*n, 1))
    real :: anorm, rcond
    real, external :: clansy

    lapack_strict_check_csytri = .false.
    if (n <= 0) return

    anorm = clansy('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call csytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call csycon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    if (info /= 0 .or. rcond < strict_rcond_gen_c) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call csytri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_csytri = (info_inv == 0)
  end function lapack_strict_check_csytri


  logical function lapack_strict_check_zsytrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info
    complex*16 :: wf(64*max(1, n))
    double precision :: rwork(max(3*n, 1))
    double precision :: anorm, rcond
    double precision, external :: zlansy

    lapack_strict_check_zsytrf = .false.
    if (n <= 0) return

    anorm = zlansy('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zsytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call zsycon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    lapack_strict_check_zsytrf = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zsytrf


  logical function lapack_strict_check_zsytri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info, info_inv
    complex*16 :: wf(64*max(1, n)), wtri(n)
    double precision :: rwork(max(3*n, 1))
    double precision :: anorm, rcond
    double precision, external :: zlansy

    lapack_strict_check_zsytri = .false.
    if (n <= 0) return

    anorm = zlansy('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zsytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call zsycon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    if (info /= 0 .or. rcond < strict_rcond_gen) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call zsytri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_zsytri = (info_inv == 0)
  end function lapack_strict_check_zsytri


  logical function lapack_strict_check_ssytrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), k, info
    real :: wf(64*max(1, n))
    real :: anorm, rcond
    real, external :: slansy

    lapack_strict_check_ssytrf = .false.
    if (n <= 0) return

    anorm = slansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call ssytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call ssycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    lapack_strict_check_ssytrf = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_ssytrf


  logical function lapack_strict_check_ssytri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    real, intent(in) :: a(lda, n)

    real :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), iwork(n), k, info, info_inv
    real :: wf(64*max(1, n)), wtri(n)
    real :: anorm, rcond
    real, external :: slansy

    lapack_strict_check_ssytri = .false.
    if (n <= 0) return

    anorm = slansy('1', uplo, n, a, lda, work)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call ssytrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call ssycon(uplo, n, af, lda, ipiv, anorm, rcond, work, iwork, info)
    if (info /= 0 .or. rcond < strict_rcond_gen) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call ssytri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_ssytri = (info_inv == 0)
  end function lapack_strict_check_ssytri


  logical function lapack_strict_check_zhetrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info
    complex*16 :: wf(64*max(1, n))
    double precision :: rwork(max(3*n, 1))
    double precision :: anorm, rcond
    double precision, external :: zlanhe

    lapack_strict_check_zhetrf = .false.
    if (n <= 0) return

    anorm = zlanhe('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zhetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call zhecon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    lapack_strict_check_zhetrf = (info == 0 .and. rcond >= strict_rcond_gen)
  end function lapack_strict_check_zhetrf


  logical function lapack_strict_check_zhetri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex*16, intent(in) :: a(lda, n)

    complex*16 :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info, info_inv
    complex*16 :: wf(64*max(1, n)), wtri(n)
    double precision :: rwork(max(3*n, 1))
    double precision :: anorm, rcond
    double precision, external :: zlanhe

    lapack_strict_check_zhetri = .false.
    if (n <= 0) return

    anorm = zlanhe('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call zhetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call zhecon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    if (info /= 0 .or. rcond < strict_rcond_gen) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call zhetri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_zhetri = (info_inv == 0)
  end function lapack_strict_check_zhetri


  logical function lapack_strict_check_chetrf(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info
    complex :: wf(64*max(1, n))
    real :: rwork(max(3*n, 1))
    real :: anorm, rcond
    real, external :: clanhe

    lapack_strict_check_chetrf = .false.
    if (n <= 0) return

    anorm = clanhe('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call chetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call checon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    lapack_strict_check_chetrf = (info == 0 .and. rcond >= strict_rcond_gen_c)
  end function lapack_strict_check_chetrf


  logical function lapack_strict_check_chetri(uplo, n, a, lda)
    character(1), intent(in) :: uplo
    integer, intent(in) :: n, lda
    complex, intent(in) :: a(lda, n)

    complex :: af(lda, n), af_inv(lda, n), work(max(3*n, 1))
    integer :: ipiv(n), k, info, info_inv
    complex :: wf(64*max(1, n)), wtri(n)
    real :: rwork(max(3*n, 1))
    real :: anorm, rcond
    real, external :: clanhe

    lapack_strict_check_chetri = .false.
    if (n <= 0) return

    anorm = clanhe('1', uplo, n, a, lda, rwork)
    af(1:lda, 1:n) = a(1:lda, 1:n)
    call chetrf(uplo, n, af, lda, ipiv, wf, 64*max(1, n), info)
    if (info /= 0) return
    do k = 1, n
      if (ipiv(k) <= 0) return
    end do

    call checon(uplo, n, af, lda, ipiv, anorm, rcond, work, info)
    if (info /= 0 .or. rcond < strict_rcond_gen_c) return

    af_inv(1:lda, 1:n) = af(1:lda, 1:n)
    call chetri(uplo, n, af_inv, lda, ipiv, wtri, info_inv)
    lapack_strict_check_chetri = (info_inv == 0)
  end function lapack_strict_check_chetri


end module lapack_linear_test_helpers
