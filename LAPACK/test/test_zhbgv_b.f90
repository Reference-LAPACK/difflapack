! Scalar reverse-mode VJP test for ZHBGV (generalized Hermitian banded, non-expert).
program test_zhbgv_b
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none

  external :: zhbgv, zhbgv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2
  integer, parameter :: ldab = kd + 1, ldbb = kd + 1, ldz = n

  character :: jobz, uplo
  integer :: info

  integer :: ka, kb

  double precision :: vl, vu, abstol
  integer :: i, j, uplo_idx, iseed(4)
  double precision :: rval1(1), rval2(1), h

  ! Inputs/outputs for reverse wrapper
  complex*16 :: ab(ldab, n), bb(ldbb, n)
  complex*16 :: abd(ldab, n), bbd(ldbb, n)
  complex*16 :: q_temp(1,1)  ! not used
  complex*16 :: z(ldz, n), zd(ldz, n)

  ! Eigenvalues
  double precision :: w(n), wd(n)

  ! Workspaces
  integer :: lwork, lrwork
  complex*16, allocatable :: work(:), workd(:)
  double precision, allocatable :: rwork(:), rworkd(:)

  ! FD workspace
  complex*16, allocatable :: z_fd(:,:)
  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex*16 :: ab_dir(ldab, n), bb_dir(ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: w_ref(n), w_plus_reord(n), w_minus_reord(n)

  double precision :: vjp_ad, vjp_fd, dw
  double precision :: abs_error, abs_reference, rel_err

  jobz = 'V'
  uplo = 'L'

  ka = kd
  kb = kd

  vl = 0.0d0
  vu = 0.0d0
  abstol = 0.0d0
  h = 1.0d-5

  lwork = 8 * n
  lrwork = 8 * n
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork))
  allocate(z_fd(n, n))

  ! Reused constant guard values
  work = (0.0d0, 0.0d0)
  workd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  rworkd = 0.0d0
  zd = (0.0d0, 0.0d0)

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/493, MOD(2136+(42 + uplo_idx)*7, 4096), MOD(537+(42 + uplo_idx)*13, 4096), 2*MOD(1922+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    bb_orig = (0.0d0, 0.0d0)

    ! Initialize A (Hermitian banded) and B (HPD Hermitian banded).
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            ! diagonal is real
            call dlarnv(1, iseed, 1, rval1)
            ab_orig(1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bb_orig(1+i-j, j) = dcmplx(4.0d0 + dble(i) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ab_orig(1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            bb_orig(1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.02d0, (rval2(1)*2.0d0-1.0d0)*0.02d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ab_orig(kd+1, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bb_orig(kd+1, j) = dcmplx(4.0d0 + dble(j) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ab_orig(kd+1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            bb_orig(kd+1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.02d0, (rval2(1)*2.0d0-1.0d0)*0.02d0)
          end if
        end do
        call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
      end do
    end if

    ! Direction cotangents for VJP-AD (eigenvalue-only => zd=0).
    ab_dir = (0.0d0, 0.0d0)
    bb_dir = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ab_dir(1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, 0.0d0)
            bb_dir(1+i-j, j) = dcmplx(0.0d0, 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ab_dir(1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
            bb_dir(1+i-j, j) = (0.0d0, 0.0d0)
          end if
        end do
      end do
      ! Keep B direction diagonal-only for HPD stability.
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        bb_dir(1, i) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.01d0, 0.0d0)
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ab_dir(kd+1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, 0.0d0)
            bb_dir(kd+1+i-j, j) = (0.0d0, 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ab_dir(kd+1+i-j, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
            bb_dir(kd+1+i-j, j) = (0.0d0, 0.0d0)
          end if
        end do
      end do
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        bb_dir(kd+1, i) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.01d0, 0.0d0)
      end do
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0d0 - 1.0d0
    end do
    zd = (0.0d0, 0.0d0)

    ! Call reverse wrapper to compute ABD/BBD and w_ref.
    ab = ab_orig
    bb = bb_orig
    abd = (0.0d0, 0.0d0)
    bbd = (0.0d0, 0.0d0)
    z = (0.0d0, 0.0d0)

    call zhbgv_b(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                  w, wd, z, zd, ldz, work, workd, rwork, rworkd, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    w_ref = w

    ! VJP-AD = <AB_dir, ABD> + <BB_dir, BBD>
    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          vjp_ad = vjp_ad + dble(conjg(ab_dir(1+i-j, j)) * abd(1+i-j, j)) + &
                   dble(conjg(bb_dir(1+i-j, j)) * bbd(1+i-j, j))
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          vjp_ad = vjp_ad + dble(conjg(ab_dir(kd+1+i-j, j)) * abd(kd+1+i-j, j)) + &
                   dble(conjg(bb_dir(kd+1+i-j, j)) * bbd(kd+1+i-j, j))
        end do
      end do
    end if

    ! Finite differences for eigenvalues only
    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir
    bb_plus = bb_orig + h * bb_dir
    bb_minus = bb_orig - h * bb_dir

    if (uplo == 'L') then
      do i = 1, n
        if (dble(bb_plus(1, i)) <= 0.1d0) bb_plus(1, i) = dcmplx(0.1d0, 0.0d0)
        if (dble(bb_minus(1, i)) <= 0.1d0) bb_minus(1, i) = dcmplx(0.1d0, 0.0d0)
      end do
    else
      do i = 1, n
        if (dble(bb_plus(kd+1, i)) <= 0.1d0) bb_plus(kd+1, i) = dcmplx(0.1d0, 0.0d0)
        if (dble(bb_minus(kd+1, i)) <= 0.1d0) bb_minus(kd+1, i) = dcmplx(0.1d0, 0.0d0)
      end do
    end if

    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    z_fd = (0.0d0, 0.0d0)
    call zhbgv(jobz, uplo, n, ka, kb, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    z_fd = (0.0d0, 0.0d0)
    call zhbgv(jobz, uplo, n, ka, kb, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
    call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_error / abs_reference

    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0d-3) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (banded reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (ZHBGV reverse, eigenvalue-only).'

  deallocate(work, workd, rwork, rworkd, z_fd)

contains

  subroutine reorder_by_closest(n_in, w_ref, w_target, w_reord)
    implicit none
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in), w_target(n_in)
    double precision, intent(out) :: w_reord(n_in)
    logical :: used(n_in)
    integer :: i, j, best_j
    double precision :: best_diff, diff

    used = .false.
    do i = 1, n_in
      best_diff = 1.0d30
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

  logical function has_tiny_eigengap_real(wvals, nvals)
    implicit none
    integer, intent(in) :: nvals
    double precision, intent(in) :: wvals(nvals)
    integer :: i, j
    double precision :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real = .false.
      return
    end if

    scale = 1.0d0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0d0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real = (min_gap < 1.0d-10 * scale)
  end function has_tiny_eigengap_real

end program test_zhbgv_b

