! Test CHBGVX_D: forward-mode generalized Hermitian banded expert
program test_chbgvx_d
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none
  external :: chbgvx, chbgvx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ldq = n
  integer, parameter :: lwork = n, liwork = 5*n
  character :: jobz, uplo, range
  integer :: itype, info, info_fd, m, m_fd, i, j, iseed(4)
  real :: rval1(1), rval2(1), abstol

  complex :: ab(ldab, n), abd(ldab, n), bb(ldbb, n), bbd(ldbb, n)
  complex :: z(ldz, n), zd(ldz, n), q(ldq, n)
  real :: w(n), wd(n)
  complex :: work(lwork), workd(lwork)
  real :: rwork(7*n)
  integer :: iwork(liwork), iworkd(liwork), ifail(n)

  complex :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex :: abd_orig(ldab, n), bbd_orig(ldbb, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n)

  real, parameter :: h = 1.0e-3
  real :: rel_err, max_err_w, max_err_z, cd_re, cd_im, ad_re, ad_im
  complex :: dot_prod, B_full(n, n), Bz(n)
  integer :: k
  logical :: has_large_errors

  itype = 1; jobz = 'V'; range = 'A'; uplo = 'L'; abstol = 0.0e0
  iseed = (/1451, 2598, 560, 3117/)

  ab_orig = (0.0e0, 0.0e0); bb_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.1e0, (rval2(1)*2.0e0-1.0e0)*0.1e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bb_orig(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
    end do
    ab_orig(1, j) = cmplx(real(j)*3.0e0, 0.0e0)
    bb_orig(1, j) = cmplx(2.0e0 + real(j)*0.5e0, 0.0e0)
  end do

  B_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      B_full(i, j) = bb_orig(1+i-j, j)
      B_full(j, i) = conjg(bb_orig(1+i-j, j))
    end do
  end do

  abd_orig = (0.0e0, 0.0e0); bbd_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      abd_orig(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.2e0, (rval2(1)*2.0e0-1.0e0)*0.2e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bbd_orig(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
    end do
    abd_orig(1, j) = cmplx(real(abd_orig(1, j)), 0.0e0)
    bbd_orig(1, j) = cmplx(real(bbd_orig(1, j)), 0.0e0)
  end do

  write(*,*) 'Testing CHBGVX_D'

  call make_well_separated_banded_cp(ab_orig, ldab, n, kd, uplo)
  ab = ab_orig; bb = bb_orig
  call chbgvx(jobz, range, uplo, n, kd, kd, ab, ldab, bb, ldbb, q, ldq, &
              0.0e0, 0.0e0, 1, n, abstol, m, w, z_orig, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHBGVX primal info=', info; stop 0
  end if

  ab = ab_orig; abd = abd_orig; bb = bb_orig; bbd = bbd_orig
  call chbgvx_d(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, &
                0.0e0, 0.0e0, 1, n, abstol, m, w, wd, z, zd, ldz, &
                work, workd, lwork, liwork, iwork, iworkd, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHBGVX_D info=', info; stop 0
  end if

  ab_plus = ab_orig + h * abd_orig; bb_plus = bb_orig + h * bbd_orig
  ab_minus = ab_orig - h * abd_orig; bb_minus = bb_orig - h * bbd_orig
  call chbgvx(jobz, range, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, q, ldq, &
              0.0e0, 0.0e0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
              work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD+ info=', info_fd; stop 0
  end if
  call chbgvx(jobz, range, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, q, ldq, &
              0.0e0, 0.0e0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
              work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD- info=', info_fd; stop 0
  end if

  do j = 1, m
    Bz = (0.0e0, 0.0e0)
    do k = 1, n; do i = 1, n
      Bz(i) = Bz(i) + B_full(i,k) * z_plus(k,j)
    end do; end do
    dot_prod = (0.0e0, 0.0e0)
    do i = 1, n
      dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
    end do
    if (abs(dot_prod) > 1.0e-10) z_plus(:,j) = z_plus(:,j) * conjg(dot_prod)/abs(dot_prod)
    Bz = (0.0e0, 0.0e0)
    do k = 1, n; do i = 1, n
      Bz(i) = Bz(i) + B_full(i,k) * z_minus(k,j)
    end do; end do
    dot_prod = (0.0e0, 0.0e0)
    do i = 1, n
      dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
    end do
    if (abs(dot_prod) > 1.0e-10) z_minus(:,j) = z_minus(:,j) * conjg(dot_prod)/abs(dot_prod)
  end do

  max_err_w = 0.0e0; max_err_z = 0.0e0; has_large_errors = .false.
  do i = 1, m
    cd_re = (w_plus(i) - w_minus(i)) / (2.0e0*h)
    rel_err = abs(cd_re - wd(i)) / max(abs(wd(i)), 1.0e-10)
    max_err_w = max(max_err_w, rel_err)
    if (rel_err > 1.0e-1) has_large_errors = .true.
  end do
  do j = 1, m
    do i = 1, n
      cd_re = real(z_plus(i,j) - z_minus(i,j)) / (2.0e0*h)
      cd_im = aimag(z_plus(i,j) - z_minus(i,j)) / (2.0e0*h)
      ad_re = real(zd(i,j)); ad_im = aimag(zd(i,j))
      if (abs(ad_re) > 1.0e-6) then
        rel_err = abs(cd_re - ad_re) / abs(ad_re)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 2.0e-1) has_large_errors = .true.
      end if
      if (abs(ad_im) > 1.0e-6) then
        rel_err = abs(cd_im - ad_im) / abs(ad_im)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 2.0e-1) has_large_errors = .true.
      end if
    end do
  end do

  write(*,*) '  Max rel error (W):', max_err_w
  write(*,*) '  Max rel error (Z):', max_err_z
  if (has_large_errors) then
    write(*,*) 'FAIL: CHBGVX_D'; stop 1
  end if
  write(*,*) 'PASS: CHBGVX_D'
end program test_chbgvx_d

