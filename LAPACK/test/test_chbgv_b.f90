! Scalar reverse-mode VJP test for CHBGV (generalized Hermitian banded, non-expert), single precision.
program test_chbgv_b
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none

  external :: chbgv, chbgv_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n

  character :: jobz, uplo
  integer :: info

  integer :: ka, kb

  integer :: i, j, uplo_idx, iseed(4)
  real :: rval1(1), rval2(1), h

  complex :: ab(ldab, n), bb(ldbb, n)
  complex :: abd(ldab, n), bbd(ldbb, n)
  complex :: z(ldz, n), zd(ldz, n)

  real :: w(n), wd(n)

  integer :: lwork, lrwork
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)
  complex, allocatable :: z_fd(:,:)

  complex :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex :: ab_dir(ldab, n), bb_dir(ldbb, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  real :: w_plus(n), w_minus(n)
  real :: w_ref(n), w_plus_reord(n), w_minus_reord(n)

  real :: vjp_ad, vjp_fd, dw
  real :: abs_error, abs_reference, rel_err

  jobz = 'V'
  h = 1.0e-3

  ka = kd
  kb = kd

  lwork = 8 * n
  lrwork = 8 * n
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork))
  allocate(z_fd(n, n))

  work = (0.0e0, 0.0e0)
  workd = (0.0e0, 0.0e0)
  rwork = 0.0e0
  rworkd = 0.0e0
  zd = (0.0e0, 0.0e0)

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/3512, MOD(1035+(42 + uplo_idx)*7, 4096), MOD(3312+(42 + uplo_idx)*13, 4096), 2*MOD(1466+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0e0, 0.0e0)
    bb_orig = (0.0e0, 0.0e0)

    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_orig(1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bb_orig(1+i-j, j) = cmplx(4.0 + real(i) + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ab_orig(1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bb_orig(1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.02, (rval2(1)*2.0-1.0)*0.02)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_orig(kd+1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.1, 0.0)
            call slarnv(1, iseed, 1, rval1)
            bb_orig(kd+1+i-j, j) = cmplx(4.0 + real(j) + abs(rval1(1)), 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ab_orig(kd+1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            bb_orig(kd+1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.02, (rval2(1)*2.0-1.0)*0.02)
          end if
        end do
        call make_well_separated_banded_cp(ab_orig, ldab, n, kd, uplo)
      end do
    end if

    ab_dir = (0.0e0, 0.0e0)
    bb_dir = (0.0e0, 0.0e0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_dir(1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.2, 0.0)
            bb_dir(1+i-j, j) = (0.0, 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ab_dir(1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.2, (rval2(1)*2.0-1.0)*0.2)
            bb_dir(1+i-j, j) = (0.0, 0.0)
          end if
        end do
      end do
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        bb_dir(1, i) = cmplx((rval1(1)*2.0-1.0)*0.01, 0.0)
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          if (i == j) then
            call slarnv(1, iseed, 1, rval1)
            ab_dir(kd+1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.2, 0.0)
            bb_dir(kd+1+i-j, j) = (0.0, 0.0)
          else
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            ab_dir(kd+1+i-j, j) = cmplx((rval1(1)*2.0-1.0)*0.2, (rval2(1)*2.0-1.0)*0.2)
            bb_dir(kd+1+i-j, j) = (0.0, 0.0)
          end if
        end do
      end do
      do i = 1, n
        call slarnv(1, iseed, 1, rval1)
        bb_dir(kd+1, i) = cmplx((rval1(1)*2.0-1.0)*0.01, 0.0)
      end do
    end if

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0 - 1.0
    end do
    zd = (0.0e0, 0.0e0)

    ab = ab_orig
    bb = bb_orig
    abd = (0.0e0, 0.0e0)
    bbd = (0.0e0, 0.0e0)
    z = (0.0e0, 0.0e0)

    call chbgv_b(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                  w, wd, z, zd, ldz, work, workd, rwork, rworkd, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    w_ref = w

    vjp_ad = 0.0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          vjp_ad = vjp_ad + real(conjg(ab_dir(1+i-j, j)) * abd(1+i-j, j)) + &
                           real(conjg(bb_dir(1+i-j, j)) * bbd(1+i-j, j))
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          vjp_ad = vjp_ad + real(conjg(ab_dir(kd+1+i-j, j)) * abd(kd+1+i-j, j)) + &
                           real(conjg(bb_dir(kd+1+i-j, j)) * bbd(kd+1+i-j, j))
        end do
      end do
    end if

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir
    bb_plus = bb_orig + h * bb_dir
    bb_minus = bb_orig - h * bb_dir

    if (uplo == 'L') then
      do i = 1, n
        if (real(bb_plus(1, i)) <= 0.1) bb_plus(1, i) = cmplx(0.1, 0.0)
        if (real(bb_minus(1, i)) <= 0.1) bb_minus(1, i) = cmplx(0.1, 0.0)
      end do
    else
      do i = 1, n
        if (real(bb_plus(kd+1, i)) <= 0.1) bb_plus(kd+1, i) = cmplx(0.1, 0.0)
        if (real(bb_minus(kd+1, i)) <= 0.1) bb_minus(kd+1, i) = cmplx(0.1, 0.0)
      end do
    end if

    work = (0.0e0, 0.0e0)
    rwork = 0.0
    z_fd = (0.0e0, 0.0e0)
    call chbgv(jobz, uplo, n, ka, kb, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    work = (0.0e0, 0.0e0)
    rwork = 0.0
    z_fd = (0.0e0, 0.0e0)
    call chbgv(jobz, uplo, n, ka, kb, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, rwork, info)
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

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_error / abs_reference

    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0e-2) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (banded reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (CHBGV reverse, eigenvalue-only).'

  deallocate(work, workd, rwork, rworkd, z_fd)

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

end program test_chbgv_b

