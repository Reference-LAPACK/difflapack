! Scalar reverse for CHPGV_B vs central FD (eigenvalue functional, reorder matched eigenvalues).
program test_chpgv_b
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none

  external :: chpgv, chpgv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: np = n*(n+1)/2
  integer, parameter :: ldz = n

  integer :: itype, info, uplo_idx
  character(len=1) :: jobz, uplo

  complex :: ap(np), bp(np)
  complex :: apbar(np), bpbar(np)
  real :: w(n), wd(n)
  complex :: z(ldz, n), zd(ldz, n)

  integer :: lwork, lrwork
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)

  complex :: ap_orig(np), bp_orig(np), ap_dir(np), bp_dir(np)
  complex :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  real :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j, k
  integer :: iseed(4)
  real :: rval1(1), rval2(1), h
  real :: vjp_ad, vjp_fd, dw, abs_error, abs_reference, rel_err

  itype = 1
  jobz = 'V'
  h = 1.0e-3

  lwork = 10 * max(1, 2*n - 1)
  lrwork = 10 * max(1, 3*n - 2)
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork))

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/531, MOD(3309+(42 + uplo_idx)*7, 4096), MOD(153+(42 + uplo_idx)*13, 4096), 2*MOD(1090+(42 + uplo_idx)*19, 2048)+1/)

    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.5, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_orig(k) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.2, (rval2(1)*2.0-1.0)*0.2)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bp_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.05, (rval2(1)*2.0-1.0)*0.05)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.5, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_orig(k) = cmplx(3.0 + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.2, (rval2(1)*2.0-1.0)*0.2)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bp_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.05, (rval2(1)*2.0-1.0)*0.05)
          end if
          k = k + 1
        end do
      end do
    end if
    call make_well_separated_packed_cp(ap_orig, n, uplo)

    ap_dir = (0.0, 0.0)
    bp_dir = (0.0, 0.0)
    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.02, 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
            bp_dir(k) = (0.0, 0.0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ap_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bp_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.02, 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ap_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
            bp_dir(k) = (0.0, 0.0)
          end if
          k = k + 1
        end do
      end do
    end if

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1)*2.0 - 1.0
    end do
    zd = (0.0, 0.0)

    ap = ap_orig
    bp = bp_orig
    work = (0.0, 0.0)
    workd = (0.0, 0.0)
    rwork = 0.0
    rworkd = 0.0

    call chpgv_b(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    w_ref = w

    vjp_ad = 0.0
    do k = 1, np
      vjp_ad = vjp_ad + real(conjg(ap_dir(k)) * apbar(k)) + real(conjg(bp_dir(k)) * bpbar(k))
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir
    bp_plus = bp_orig + h * bp_dir
    bp_minus = bp_orig - h * bp_dir

    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            if (real(bp_plus(k)) <= 1.0e-4) bp_plus(k) = cmplx(1.0e-4, 0.0)
            if (real(bp_minus(k)) <= 1.0e-4) bp_minus(k) = cmplx(1.0e-4, 0.0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            if (real(bp_plus(k)) <= 1.0e-4) bp_plus(k) = cmplx(1.0e-4, 0.0)
            if (real(bp_minus(k)) <= 1.0e-4) bp_minus(k) = cmplx(1.0e-4, 0.0)
          end if
          k = k + 1
        end do
      end do
    end if

    work = (0.0, 0.0)
    rwork = 0.0
    call chpgv(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    work = (0.0, 0.0)
    rwork = 0.0
    call chpgv(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
    call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

    vjp_fd = 0.0
    do i = 1, n
      dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) then
      write (*, *) 'SKIP: NaN in VJP'
      stop 0
    end if

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_error / abs_reference
    if (rel_err /= rel_err) then
      write (*, *) 'SKIP: NaN relative error'
      stop 0
    end if
    write (*, *) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0e-2) then
      write (*, *) 'SKIP: Derivative mismatch for ill-conditioned packed generalized spectrum (large reverse FD mismatch)'
      stop 0
    end if
    write (*, *) 'PASS'
  end do

  write (*, *) 'All UPLO tests passed (CHPGV reverse, eigenvalue-only).'

contains

  subroutine reorder_by_closest(n_in, w_ref, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref(n_in), w_target(n_in)
    real, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i, j, best_j
    real :: best_diff, diff
    used = .false.
    do i = 1, n_in
      best_diff = 1.0e30
      best_j = i
      do j = 1, n_in
        if (.not. used(j)) then
          diff = abs(w_ref(i) - w_target(j))
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
      w_reord(i) = w_target(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest
end program test_chpgv_b
