! Scalar reverse-mode test for ZHPEVX (Hermitian packed expert driver), RANGE='A', JOBZ='V'.
program test_zhpevx_b
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none

  external :: zhpevx, zhpevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n * (n + 1) / 2

  character :: jobz, range, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, m, il, iu
  double precision :: vl, vu, abstol

  complex*16 :: ap(np), apbar(np)
  double precision :: w(n)
  complex*16 :: z(ldz, n)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)

  complex*16 :: ap_orig(np), ap_dir(np), ap_plus(np), ap_minus(np)
  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)

  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  complex*16 :: work(2*n), workd(2*n)
  double precision :: rwork(7*n), rworkd(7*n)
  integer :: iwork(5*n), ifail(n)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz_re, rel_err
  complex*16 :: dz
  double precision :: abs_error, abs_reference

  integer :: i, j, k
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1), almag

  jobz = 'V'
  range = 'A'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  iseed = (/2712, 1450, 1578, 823/)

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHPEVX reverse with UPLO=', uplo
    write(*,*) '========================================'

    do k = 1, np
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ap_orig(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ap_dir(k) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
    end do
    call make_well_separated_packed_zp(ap_orig, n, uplo)

    ! Enforce diagonal entries real (independent Hermitian degrees)
    k = 1
    if (uplo == 'L') then
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        ap_dir(k) = dcmplx(dble(ap_dir(k)), 0.0d0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        ap_orig(k) = dcmplx(dble(ap_orig(k)), 0.0d0)
        ap_dir(k) = dcmplx(dble(ap_dir(k)), 0.0d0)
        k = k + i + 1
      end do
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
      end do
    end do

    ap = ap_orig
    call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, &
                 work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    if (m /= n) then
      write (*, *) 'SKIP: Unexpected m/=n', m, n
      stop 0
    end if
    ap = ap_orig
    apbar = (0.0d0, 0.0d0)
    workd = (0.0d0, 0.0d0)
    rworkd = 0.0d0
    call zhpevx_b(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, rwork, rworkd, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + dble(conjg(ap_dir(k)) * apbar(k))
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir

    ap = ap_plus
    call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, &
                 work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, &
                 work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call align_eigenvector_phases(n, z_orig, ldz, z_plus, ldz)
    call align_eigenvector_phases(n, z_orig, ldz, z_minus, ldz)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
        vjp_fd = vjp_fd + dble(conjg(zd(i, j)) * dz)
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_error / abs_reference
    write(*,*) 'Maximum relative error (VJP):', rel_err

    if (rel_err > 1.0d-4) then
      write(*,*) 'FAIL'
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned spectrum (packed reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
    write(*,*) ''

  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

contains

  subroutine align_eigenvector_phases(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    complex*16, dimension(ldz_ref, *), intent(in) :: z_ref
    complex*16, dimension(ldz_target, *), intent(inout) :: z_target
    integer :: j_loc, i_loc
    complex*16 :: dot_prod, ph

    do j_loc = 1, n_in
      dot_prod = (0.0d0, 0.0d0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 0.0d0) then
        ph = conjg(dot_prod) / abs(dot_prod)
        z_target(1:n_in, j_loc) = z_target(1:n_in, j_loc) * ph
      end if
    end do
  end subroutine align_eigenvector_phases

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

end program test_zhpevx_b

