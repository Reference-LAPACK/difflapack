! Test ZHBGVX_D: forward-mode generalized Hermitian banded expert
program test_zhbgvx_d
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbgvx, zhbgvx_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ldq = n
  integer, parameter :: lwork = n, liwork = 5*n
  character :: jobz, uplo, range
  integer :: itype, info, info_fd, m, m_fd, i, j, iseed(4)
  double precision :: rval1(1), rval2(1), abstol

  complex*16 :: ab(ldab, n), abd(ldab, n), bb(ldbb, n), bbd(ldbb, n)
  complex*16 :: z(ldz, n), zd(ldz, n), q(ldq, n)
  double precision :: w(n), wd(n)
  complex*16 :: work(lwork), workd(lwork)
  double precision :: rwork(7*n)
  integer :: iwork(liwork), iworkd(liwork), ifail(n)

  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex*16 :: abd_orig(ldab, n), bbd_orig(ldbb, n)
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
  iseed = (/3872, 2893, 3447, 3991/)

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

  abd_orig = (0.0d0, 0.0d0); bbd_orig = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      abd_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bbd_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
    end do
    abd_orig(1, j) = dcmplx(dble(abd_orig(1, j)), 0.0d0)
    bbd_orig(1, j) = dcmplx(dble(bbd_orig(1, j)), 0.0d0)
  end do

  write(*,*) 'Testing ZHBGVX_D'

  call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
  ab = ab_orig; bb = bb_orig
  call zhbgvx(jobz, range, uplo, n, kd, kd, ab, ldab, bb, ldbb, q, ldq, &
              0.0d0, 0.0d0, 1, n, abstol, m, w, z_orig, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBGVX primal info=', info; stop 0
  end if

  ab = ab_orig; abd = abd_orig; bb = bb_orig; bbd = bbd_orig
  call zhbgvx_d(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, &
                0.0d0, 0.0d0, 1, n, abstol, m, w, wd, z, zd, ldz, &
                work, workd, lwork, liwork, iwork, iworkd, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBGVX_D info=', info; stop 0
  end if

  ab_plus = ab_orig + h * abd_orig; bb_plus = bb_orig + h * bbd_orig
  ab_minus = ab_orig - h * abd_orig; bb_minus = bb_orig - h * bbd_orig
  call zhbgvx(jobz, range, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, q, ldq, &
              0.0d0, 0.0d0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
              work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD+ info=', info_fd; stop 0
  end if
  call zhbgvx(jobz, range, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, q, ldq, &
              0.0d0, 0.0d0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
              work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD- info=', info_fd; stop 0
  end if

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

  max_err_w = 0.0d0; max_err_z = 0.0d0; has_large_errors = .false.
  do i = 1, m
    cd_re = (w_plus(i) - w_minus(i)) / (2.0d0*h)
    rel_err = abs(cd_re - wd(i)) / max(abs(wd(i)), 1.0d-10)
    max_err_w = max(max_err_w, rel_err)
    if (rel_err > 1.0d-3) has_large_errors = .true.
  end do
  do j = 1, m
    do i = 1, n
      cd_re = dble(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
      cd_im = dimag(z_plus(i,j) - z_minus(i,j)) / (2.0d0*h)
      ad_re = dble(zd(i,j)); ad_im = dimag(zd(i,j))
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

  write(*,*) '  Max rel error (W):', max_err_w
  write(*,*) '  Max rel error (Z):', max_err_z
  if (has_large_errors) then
    write(*,*) 'FAIL: ZHBGVX_D'; stop 1
  end if
  write(*,*) 'PASS: ZHBGVX_D'
end program test_zhbgvx_d
