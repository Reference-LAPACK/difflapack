! Test program for CHBEV vector forward mode (CHBEV_DV)
! Hermitian band storage. Validates vs central finite differences.
program test_chbev_dv
  implicit none
  external :: chbev, chbev_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ndir = 2
  integer, parameter :: lwork = max(1, n)
  character :: jobz, uplo
  integer :: info, idir, i, j, iseed(4), info_fd
  complex :: ab(ldab, n), abd(ndir, ldab, n)
  real :: w(n), wd(ndir, n)
  complex :: z(ldz, n), zd(ndir, n, ldz)
  complex :: work(lwork), workd(lwork, ndir)
  real :: rwork(3*n-2), rworkd(3*n-2)
  complex :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: w_fwd(n), w_bwd(n)
  complex :: z_fwd(ldz, n), z_bwd(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(3*n-2)
  real :: max_err_w, max_err_z, rel_err
  real :: central_diff_re, central_diff_im, ad_re, ad_im
  complex :: dot_prod
  real :: rval1(1), rval2(1)
  logical :: has_large_errors

  jobz = 'V'
  uplo = 'L'
  iseed = (/3919, 1450, 3507, 2297/)

  ab = (0.0E0, 0.0E0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ab(i, j) = cmplx((rval1(1) * 2.0E0 - 1.0E0) * 0.1E0, (rval2(1) * 2.0E0 - 1.0E0) * 0.1E0)
    end do
    ab(1, j) = cmplx(real(j) * 3.0E0, 0.0E0)
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call slarnv(1, iseed, 1, rval1)
        call slarnv(1, iseed, 1, rval2)
        abd(idir, i, j) = cmplx(rval1(1) * 2.0E0 - 1.0E0, rval2(1) * 2.0E0 - 1.0E0)
      end do
      abd(idir, 1, j) = cmplx(real(abd(idir, 1, j)), 0.0E0)
    end do
  end do
  ab_orig = ab
  abd_dir = abd

  call chbev_dv(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
                work, workd, lwork, rwork, rworkd, info, ndir)
  if (info /= 0) then
    if (info == -301) then
      write(*,*) 'SKIP: Repeated eigenvalues'
      stop 0
    end if
    write(*,*) 'FAIL: CHBEV_DV returned info = ', info
    stop 1
  end if

  has_large_errors = .false.
  max_err_w = 0.0E0
  max_err_z = 0.0E0

  do idir = 1, ndir
    ab_plus = ab_orig + 1.0E-3 * abd_dir(idir, 1:ldab, 1:n)
    call chbev(jobz, uplo, n, kd, ab_plus, ldab, w_fwd, z_fwd, ldz, work_fd, rwork_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    ab_minus = ab_orig - 1.0E-3 * abd_dir(idir, 1:ldab, 1:n)
    call chbev(jobz, uplo, n, kd, ab_minus, ldab, w_bwd, z_bwd, ldz, work_fd, rwork_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, n
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_fwd(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_fwd(:,j) = z_fwd(:,j) * conjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_bwd(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_bwd(:,j) = z_bwd(:,j) * conjg(dot_prod) / abs(dot_prod)
    end do

    do i = 1, n
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0E0 * 1.0E-3) - wd(idir, i)) &
                / max(abs(wd(idir, i)), 1.0E-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0E-1) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        central_diff_re = real(z_fwd(i,j) - z_bwd(i,j)) / (2.0E0 * 1.0E-3)
        central_diff_im = aimag(z_fwd(i,j) - z_bwd(i,j)) / (2.0E0 * 1.0E-3)
        ad_re = real(zd(idir, i, j))
        ad_im = aimag(zd(idir, i, j))
        if (abs(ad_re) > 1.0E-3) then
          rel_err = abs(central_diff_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 5.0E-1) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0E-3) then
          rel_err = abs(central_diff_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 5.0E-1) has_large_errors = .true.
        end if
      end do
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z

  if (has_large_errors) then
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  else
    write(*,*) 'PASS: Derivatives are accurate'
  end if
end program test_chbev_dv
