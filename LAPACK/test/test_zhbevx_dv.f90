! Test program for ZHBEVX vector forward mode (ZHBEVX_DV)
! Hermitian banded expert eigenvalue (standard, not generalized).
! Validates vs central finite differences.
program test_zhbevx_dv
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbevx, zhbevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldq = n, ldz = n, ndir = 2
  integer, parameter :: il = 1, iu = n, lwork = n
  double precision, parameter :: h = 1.0d-6
  character :: jobz, range, uplo
  integer :: info, m, idir, i, j, iseed(4), ifail(n), iwork(5*n)
  complex*16 :: ab(ldab, n), abd(ndir, ldab, n), q(ldq, n), qd(ndir, ldq, n)
  double precision :: w(n), wd(ndir, n)
  complex*16 :: z(ldz, n), zd(ndir, n, ldz)
  complex*16 :: work(lwork), workd(lwork, ndir)
  double precision :: rwork(7*n)
  double precision :: vl, vu
  complex*16 :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: w_fwd(n), w_bwd(n)
  complex*16 :: z_fwd(ldz, n), z_bwd(ldz, n), q_fd(ldq, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(7*n)
  integer :: info_fd, m_fd, ifail_fd(n), iwork_fd(5*n)
  double precision :: max_err_w, max_err_z, rel_err
  double precision :: central_diff_re, central_diff_im, ad_re, ad_im
  double precision :: rval1(1), rval2(1)
  complex*16 :: dot_prod
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  iseed = (/2230, 1545, 2194, 731/)

  ab = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ab(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
    end do
    ab(1, j) = dcmplx(dble(j) * 3.0d0, 0.0d0)
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        abd(idir, i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
      end do
      abd(idir, 1, j) = dcmplx(dble(abd(idir, 1, j)), 0.0d0)
    end do
  end do
  ab_orig = ab
  call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
  abd_dir = abd
  ab = ab_orig

  call zhbevx_dv(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, vl, vu, il, iu, 0.0d0, m, &
    w, wd, z, zd, ldz, work, workd, rwork, lwork, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < 1) then
    if (info == -301) then
      write(*,*) 'SKIP: Repeated eigenvalues'
      stop 0
    end if
    write(*,*) 'FAIL: ZHBEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  has_large_errors = .false.
  max_err_w = 0.0d0
  max_err_z = 0.0d0

  do idir = 1, ndir
    ab_plus = ab_orig + h * abd_dir(idir, 1:ldab, 1:n)
    call zhbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q_fd, ldq, vl, vu, il, iu, 0.0d0, m_fd, &
      w_fwd, z_fwd, ldz, work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd /= m) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd, ' m = ', m_fd
      stop 1
    end if
    ab_minus = ab_orig - h * abd_dir(idir, 1:ldab, 1:n)
    call zhbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q_fd, ldq, vl, vu, il, iu, 0.0d0, m_fd, &
      w_bwd, z_bwd, ldz, work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if

    do j = 1, m
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_fwd(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_fwd(:,j) = z_fwd(:,j) * conjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z(i,j)) * z_bwd(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_bwd(:,j) = z_bwd(:,j) * conjg(dot_prod) / abs(dot_prod)
    end do

    do i = 1, m
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0d0 * h) - wd(idir, i)) &
                / max(abs(wd(idir, i)), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-1) has_large_errors = .true.
    end do
    do j = 1, m
      do i = 1, n
        central_diff_re = dble(z_fwd(i,j) - z_bwd(i,j)) / (2.0d0 * h)
        central_diff_im = dimag(z_fwd(i,j) - z_bwd(i,j)) / (2.0d0 * h)
        ad_re = dble(zd(idir, i, j))
        ad_im = dimag(zd(idir, i, j))
        if (abs(ad_re) > 1.0d-8) then
          rel_err = abs(central_diff_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-1) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0d-8) then
          rel_err = abs(central_diff_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-1) has_large_errors = .true.
        end if
      end do
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  write(*,*) 'PASS'
end program test_zhbevx_dv
