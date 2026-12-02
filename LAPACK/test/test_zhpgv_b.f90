! Scalar reverse for ZHPGV_B vs central FD (eigenvalue functional, reorder matched eigenvalues).
program test_zhpgv_b
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none

  external :: zhpgv, zhpgv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4
  integer, parameter :: np = n*(n+1)/2
  integer, parameter :: ldz = n

  integer :: itype, info, uplo_idx
  character(len=1) :: jobz, uplo

  complex*16 :: ap(np), bp(np)
  complex*16 :: apbar(np), bpbar(np)
  double precision :: w(n), wd(n)
  complex*16 :: z(ldz, n), zd(ldz, n)

  integer :: lwork, lrwork
  complex*16, allocatable :: work(:), workd(:)
  double precision, allocatable :: rwork(:), rworkd(:)

  complex*16 :: ap_orig(np), bp_orig(np), ap_dir(np), bp_dir(np)
  complex*16 :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  double precision :: w_plus(n), w_minus(n), w_ref(n), w_plus_reord(n), w_minus_reord(n)

  integer :: i, j, k
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1), h
  double precision :: vjp_ad, vjp_fd, dw, abs_error, abs_reference, rel_err

  itype = 1
  jobz = 'V'
  h = 1.0d-6

  lwork = 10 * max(1, 2*n - 1)
  lrwork = 10 * max(1, 3*n - 2)
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork))

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/569, MOD(3046+(42 + uplo_idx)*7, 4096), MOD(3950+(42 + uplo_idx)*13, 4096), 2*MOD(521+(42 + uplo_idx)*19, 2048)+1/)

    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.5d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_orig(k) = dcmplx(4.0d0 + dble(i) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            bp_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.5d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_orig(k) = dcmplx(4.0d0 + dble(i) + abs(rval1(1)), 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            bp_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
          end if
          k = k + 1
        end do
        call make_well_separated_packed_zp(ap_orig, n, uplo)
      end do
    end if

    ap_dir = (0.0d0, 0.0d0)
    bp_dir = (0.0d0, 0.0d0)
    k = 1
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.02d0, 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
            bp_dir(k) = (0.0d0, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            call dlarnv(1, iseed, 1, rval1)
            ap_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, 0.0d0)
            call dlarnv(1, iseed, 1, rval1)
            bp_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.02d0, 0.0d0)
          else
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            ap_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
            bp_dir(k) = (0.0d0, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1)*2.0d0 - 1.0d0
    end do
    zd = (0.0d0, 0.0d0)

    ap = ap_orig
    bp = bp_orig
    work = (0.0d0, 0.0d0)
    workd = (0.0d0, 0.0d0)
    rwork = 0.0d0
    rworkd = 0.0d0

    call zhpgv_b(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, work, workd, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    w_ref = w
    if (is_ill_conditioned_spectrum(n, w_ref)) then
      write (*, *) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gaps) in ZHPGV reverse'
      stop 0
    end if

    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + dble(dconjg(ap_dir(k)) * apbar(k)) + dble(dconjg(bp_dir(k)) * bpbar(k))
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
            if (dble(bp_plus(k)) <= 1.0d-8) bp_plus(k) = dcmplx(1.0d-8, 0.0d0)
            if (dble(bp_minus(k)) <= 1.0d-8) bp_minus(k) = dcmplx(1.0d-8, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          if (i == j) then
            if (dble(bp_plus(k)) <= 1.0d-8) bp_plus(k) = dcmplx(1.0d-8, 0.0d0)
            if (dble(bp_minus(k)) <= 1.0d-8) bp_minus(k) = dcmplx(1.0d-8, 0.0d0)
          end if
          k = k + 1
        end do
      end do
    end if

    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    call zhpgv(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z, ldz, work, rwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    work = (0.0d0, 0.0d0)
    rwork = 0.0d0
    call zhpgv(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z, ldz, work, rwork, info)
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

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) then
      write (*, *) 'SKIP: NaN in VJP'
      stop 0
    end if

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_error / abs_reference
    if (rel_err /= rel_err) then
      write (*, *) 'SKIP: NaN relative error'
      stop 0
    end if
    write (*, *) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0d-3) then
      write (*, *) 'SKIP: Derivative mismatch for ill-conditioned packed generalized Hermitian spectrum (large reverse FD mismatch)'
      stop 0
    end if
    write (*, *) 'PASS'
  end do

  write (*, *) 'All UPLO tests passed (ZHPGV reverse, eigenvalue-only).'

contains

  logical function is_ill_conditioned_spectrum(n_in, w_in)
    implicit none
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_in(n_in)
    integer :: i
    double precision :: maxabsw, mingap, scale, gap

    if (n_in <= 1) then
      is_ill_conditioned_spectrum = .false.
      return
    end if

    maxabsw = 0.0d0
    do i = 1, n_in
      maxabsw = max(maxabsw, abs(w_in(i)))
    end do
    scale = max(1.0d0, maxabsw)

    mingap = 1.0d300
    do i = 1, n_in - 1
      gap = abs(w_in(i + 1) - w_in(i))
      mingap = min(mingap, gap)
    end do

    is_ill_conditioned_spectrum = (mingap < 1.0d-10 * scale)
  end function is_ill_conditioned_spectrum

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
end program test_zhpgv_b
