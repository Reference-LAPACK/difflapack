! Test ZHBEVD_DV: vector forward-mode Hermitian banded D&C
program test_zhbevd_dv
  implicit none
  external :: zhbevd, zhbevd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ndir = 2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: info, info_fd, idir, i, j, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ab(ldab, n), abd(ndir, ldab, n)
  double precision :: w(n), wd(ndir, n)
  complex*16 :: z(ldz, n), zd(ndir, n, ldz)
  complex*16 :: work(lwork), workd(lwork, ndir)
  double precision :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)

  complex*16 :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  complex*16 :: ab_fwd(ldab, n), ab_bwd(ldab, n)
  complex*16 :: z_orig(ldz, n), z_fwd(ldz, n), z_bwd(ldz, n)
  double precision :: w_fwd(n), w_bwd(n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  double precision, parameter :: h = 1.0d-6
  double precision :: rel_err, max_err_w, max_err_z, cd_re, cd_im, ad_re, ad_im
  complex*16 :: dot_prod
  logical :: has_large_errors

  jobz = 'V'; uplo = 'L'
  iseed = (/2850, 2026, 3657, 1/)

  ab = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ab(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
    end do
    ab(1, j) = dcmplx(dble(j)*3.0d0, 0.0d0)
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        abd(idir, i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
      end do
      abd(idir, 1, j) = dcmplx(dble(abd(idir, 1, j)), 0.0d0)
    end do
  end do
  ab_orig = ab; abd_dir = abd

  ab = ab_orig
  call zhbevd(jobz, uplo, n, kd, ab, ldab, w, z_orig, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBEVD primal info=', info; stop 0
  end if

  ab = ab_orig; abd = abd_dir
  call zhbevd_dv(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
                 work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  if (info == -301) then
    write(*,*) 'SKIP: Repeated eigenvalues'; stop 0
  end if
  if (info /= 0) then
    write(*,*) 'FAIL: ZHBEVD_DV info=', info; stop 1
  end if

  has_large_errors = .false.; max_err_w = 0.0d0; max_err_z = 0.0d0
  do idir = 1, ndir
    ab_fwd = ab_orig + h * abd_dir(idir, 1:ldab, 1:n)
    call zhbevd(jobz, uplo, n, kd, ab_fwd, ldab, w_fwd, z_fwd, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    ab_bwd = ab_orig - h * abd_dir(idir, 1:ldab, 1:n)
    call zhbevd(jobz, uplo, n, kd, ab_bwd, ldab, w_bwd, z_bwd, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)

    do j = 1, n
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_fwd(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_fwd(:,j) = z_fwd(:,j) * dconjg(dot_prod)/abs(dot_prod)
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_bwd(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_bwd(:,j) = z_bwd(:,j) * dconjg(dot_prod)/abs(dot_prod)
    end do

    do i = 1, n
      rel_err = abs((w_fwd(i)-w_bwd(i))/(2.0d0*h) - wd(idir,i)) / max(abs(wd(idir,i)), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        cd_re = dble(z_fwd(i,j)-z_bwd(i,j))/(2.0d0*h)
        cd_im = dimag(z_fwd(i,j)-z_bwd(i,j))/(2.0d0*h)
        ad_re = dble(zd(idir,i,j)); ad_im = dimag(zd(idir,i,j))
        if (abs(ad_re) > 1.0d-6) then
          rel_err = abs(cd_re-ad_re)/abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0d-6) then
          rel_err = abs(cd_im-ad_im)/abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
      end do
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then
    write(*,*) 'FAIL: Large errors'; stop 1
  end if
  write(*,*) 'PASS: ZHBEVD_DV derivatives accurate'
end program test_zhbevd_dv
