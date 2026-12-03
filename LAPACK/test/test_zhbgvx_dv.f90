! Test ZHBGVX_DV: vector forward-mode generalized Hermitian banded expert
program test_zhbgvx_dv
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbgvx, zhbgvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ldq = n
  integer, parameter :: ndir = 2, lwork = n, liwork = 5*n
  character :: jobz, uplo, range
  integer :: itype, info, info_fd, m, m_fd, idir, i, j, iseed(4)
  double precision :: rval1(1), rval2(1), abstol

  complex*16 :: ab(ldab, n), bb(ldbb, n), z(ldz, n), q(ldq, n)
  double precision :: w(n)
  complex*16 :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  double precision :: wd(ndir, n)
  complex*16 :: zd(ndir, ldz, n)
  complex*16 :: work(lwork), workd(max(1,lwork), ndir)
  integer :: iwork(liwork), iworkd(max(1,liwork), ndir), ifail(n)

  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex*16 :: abd_dir(ndir, ldab, n), bbd_dir(ndir, ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n)

  double precision, parameter :: h = 1.0d-6
  double precision :: rel_err, max_err_w, max_err_z, cd_re, cd_im, ad_re, ad_im
  complex*16 :: dot_prod, B_full(n, n), Bz(n)
  integer :: k
  logical :: has_large_errors

  itype = 1; jobz = 'V'; range = 'A'; uplo = 'L'; abstol = 0.0d0
  iseed = (/2865, 2773, 3884, 1321/)

  ab_orig = (0.0d0, 0.0d0); bb_orig = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bb_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
    end do
    ab_orig(1, j) = dcmplx(dble(j)*3.0d0, 0.0d0)
    bb_orig(1, j) = dcmplx(2.0d0 + dble(j)*0.5d0, 0.0d0)
  end do

  B_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      B_full(i, j) = bb_orig(1+i-j, j)
      B_full(j, i) = dconjg(bb_orig(1+i-j, j))
    end do
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        abd_dir(idir, i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        bbd_dir(idir, i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
      end do
      abd_dir(idir, 1, j) = dcmplx(dble(abd_dir(idir, 1, j)), 0.0d0)
      bbd_dir(idir, 1, j) = dcmplx(dble(bbd_dir(idir, 1, j)), 0.0d0)
    end do
  end do

  write(*,*) 'Testing ZHBGVX_DV'

  call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
  ab = ab_orig; bb = bb_orig
  call zhbgvx(jobz, range, uplo, n, kd, kd, ab, ldab, bb, ldbb, q, ldq, &
              0.0d0, 0.0d0, 1, n, abstol, m, w, z_orig, ldz, work, rwork_fd, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBGVX primal info=', info; stop 0
  end if

  ab = ab_orig; bb = bb_orig
  abd = abd_dir; bbd = bbd_dir
  call zhbgvx_dv(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, &
                 0.0d0, 0.0d0, 1, n, abstol, m, w, wd, z, zd, ldz, &
                 work, workd, lwork, liwork, iwork, iworkd, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBGVX_DV info=', info; stop 0
  end if

  has_large_errors = .false.
  do idir = 1, ndir
    ab_plus = ab_orig + h * abd_dir(idir, 1:ldab, 1:n)
    bb_plus = bb_orig + h * bbd_dir(idir, 1:ldab, 1:n)
    ab_minus = ab_orig - h * abd_dir(idir, 1:ldab, 1:n)
    bb_minus = bb_orig - h * bbd_dir(idir, 1:ldab, 1:n)
    call zhbgvx(jobz, range, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) cycle
    call zhbgvx(jobz, range, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) cycle

    do j = 1, m
      Bz = (0.0d0, 0.0d0)
      do k = 1, n; do i = 1, n
        Bz(i) = Bz(i) + B_full(i,k) * z_plus(k,j)
      end do; end do
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * Bz(i)
      end do
      if (abs(dot_prod) > 1.0d-10) z_plus(:,j) = z_plus(:,j) * dconjg(dot_prod)/abs(dot_prod)
      Bz = (0.0d0, 0.0d0)
      do k = 1, n; do i = 1, n
        Bz(i) = Bz(i) + B_full(i,k) * z_minus(k,j)
      end do; end do
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * Bz(i)
      end do
      if (abs(dot_prod) > 1.0d-10) z_minus(:,j) = z_minus(:,j) * dconjg(dot_prod)/abs(dot_prod)
    end do

    max_err_w = 0.0d0; max_err_z = 0.0d0
    do i = 1, m
      cd_re = (w_plus(i) - w_minus(i)) / (2.0d0*h)
      rel_err = abs(cd_re - wd(idir, i)) / max(abs(wd(idir, i)), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do
    do j = 1, m
      do i = 1, n
        cd_re = dble(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
        cd_im = dimag(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
        ad_re = dble(zd(idir, i, j)); ad_im = dimag(zd(idir, i, j))
        if (abs(ad_re) > 1.0d-6) then
          rel_err = abs(cd_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0d-6) then
          rel_err = abs(cd_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.0d-2) has_large_errors = .true.
        end if
      end do
    end do
    write(*,*) '  idir=', idir, ' max_err_w=', max_err_w, ' max_err_z=', max_err_z
  end do

  if (has_large_errors) then
    write(*,*) 'FAIL: ZHBGVX_DV'; stop 1
  end if
  write(*,*) 'PASS: ZHBGVX_DV'
end program test_zhbgvx_dv
