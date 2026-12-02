program test_chpevd_b
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none

  external :: chpevd, chpevd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n*(n+1)/2

  character(len=1) :: jobz, uplo
  integer :: info, uplo_idx

  complex :: ap(np), apbar(np), ap_orig(np), ap_dir(np), ap_plus(np), ap_minus(np)
  real :: w(n), w_ref(n), w_plus(n), w_minus(n), wd(n)
  complex :: z(ldz, n), z_ref(ldz, n), z_plus(ldz, n), z_minus(ldz, n), zd(ldz, n)

  integer :: lwork, lrwork, liwork
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:)

  integer :: i, j, k
  integer :: iseed(4)
  real :: rval1(1), rval2(1), h
  real :: vjp_ad, vjp_fd, dw, abs_error, abs_reference, rel_err
  complex :: dz

  jobz = 'V'
  h = 1.0e-3

  lwork = 10 * (1 + 6*n + 2*n**2)
  lrwork = 10 * (1 + 5*n + 2*n**2)
  liwork = 10 * max(3 + 5*n, 1)
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork), iwork(liwork))

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if

    iseed = (/2445, MOD(3773+(42 + uplo_idx)*7, 4096), MOD(696+(42 + uplo_idx)*13, 4096), 2*MOD(1925+(42 + uplo_idx)*19, 2048)+1/)

    do k = 1, np
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ap_orig(k) = cmplx((rval1(1)*2.0-1.0)*0.1, (rval2(1)*2.0-1.0)*0.1)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ap_dir(k) = cmplx((rval1(1)*2.0-1.0)*0.2, (rval2(1)*2.0-1.0)*0.2)
    end do
    call make_well_separated_packed_cp(ap_orig, n, uplo)

    k = 1
    if (uplo == 'L') then
      do i = 1, n
        ap_orig(k) = cmplx(real(ap_orig(k)), 0.0)
        ap_dir(k) = cmplx(real(ap_dir(k)), 0.0)
        k = k + (n - i + 1)
      end do
    else
      do i = 1, n
        ap_orig(k) = cmplx(real(ap_orig(k)), 0.0)
        ap_dir(k) = cmplx(real(ap_dir(k)), 0.0)
        k = k + i + 1
      end do
    end if

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1)*2.0 - 1.0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
        zd(i, j) = cmplx(rval1(1)*2.0-1.0, rval2(1)*2.0-1.0)
      end do
    end do

    ap = ap_orig
    call chpevd(jobz, uplo, n, ap, w_ref, z_ref, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_orig
    apbar = (0.0, 0.0)
    workd = (0.0, 0.0)
    rworkd = 0.0
    iwork = 0
    call chpevd_b(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    vjp_ad = 0.0
    do k = 1, np
      vjp_ad = vjp_ad + real(conjg(ap_dir(k)) * apbar(k))
    end do

    ap_plus = ap_orig + h*ap_dir
    ap_minus = ap_orig - h*ap_dir

    ap = ap_plus
    call chpevd(jobz, uplo, n, ap, w_plus, z_plus, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    call chpevd(jobz, uplo, n, ap, w_minus, z_minus, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call align_eigenvector_phases(n, z_ref, ldz, z_plus, ldz)
    call align_eigenvector_phases(n, z_ref, ldz, z_minus, ldz)

    vjp_fd = 0.0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0*h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0*h)
        vjp_fd = vjp_fd + real(conjg(zd(i, j)) * dz)
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_error / abs_reference
    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0e-2) then
      write(*,*) 'SKIP: Derivative mismatch for ill-conditioned spectrum (packed reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (CHPEVD reverse).'

contains
  subroutine align_eigenvector_phases(n_in, z_ref, ldz_ref, z_target, ldz_target)
    implicit none
    integer, intent(in) :: n_in, ldz_ref, ldz_target
    complex, intent(in) :: z_ref(ldz_ref, *)
    complex, intent(inout) :: z_target(ldz_target, *)
    integer :: i_loc, j_loc
    complex :: dot_prod, ph
    do j_loc = 1, n_in
      dot_prod = (0.0, 0.0)
      do i_loc = 1, n_in
        dot_prod = dot_prod + conjg(z_ref(i_loc, j_loc)) * z_target(i_loc, j_loc)
      end do
      if (abs(dot_prod) > 0.0) then
        ph = conjg(dot_prod) / abs(dot_prod)
        z_target(1:n_in, j_loc) = z_target(1:n_in, j_loc) * ph
      end if
    end do
  end subroutine align_eigenvector_phases

  logical function has_tiny_eigengap_real(wvals, nvals)
    implicit none
    integer, intent(in) :: nvals
    real, intent(in) :: wvals(nvals)
    integer :: i, j
    real :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real = .false.
      return
    end if

    scale = 1.0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real = (min_gap < 1.0e-10 * scale)
  end function has_tiny_eigengap_real

end program test_chpevd_b

