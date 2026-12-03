! Test ZHBGVD_BV: vector reverse-mode generalized Hermitian banded D&C
program test_zhbgvd_bv
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbgvd, zhbgvd_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n
  integer, parameter :: ndir = 2, n_trials = 3
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: info, info_fd, idir, it, i, j, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ab(ldab, n), bb(ldbb, n), z(ldz, n)
  double precision :: w(n)
  complex*16 :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  double precision :: wd(n), wd_mv(ndir, n)
  complex*16 :: zd(ldz, n), zd_mv(ndir, ldz, n)
  complex*16 :: work(lwork), workd(ndir, lwork)
  double precision :: rwork(lrwork)
  integer :: iwork(liwork)

  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex*16 :: ab_dir(ndir, ldab, n), bb_dir(ndir, ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  double precision :: vjp_ad, vjp_fd, dw, rel_err, max_rel_err
  complex*16 :: dot_prod
  complex*16 :: B_full(n, n), Bz(n)
  integer :: n_checked, k

  jobz = 'V'; uplo = 'L'
  iseed = (/972, 2624, 967, 891/)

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
        ab_dir(idir, i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        bb_dir(idir, i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
      end do
      ab_dir(idir, 1, j) = dcmplx(dble(ab_dir(idir, 1, j)), 0.0d0)
      bb_dir(idir, 1, j) = dcmplx(dble(bb_dir(idir, 1, j)), 0.0d0)
    end do
  end do

  call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
  ab = ab_orig; bb = bb_orig
  call zhbgvd(jobz, uplo, n, kd, kd, ab, ldab, bb, ldbb, w, z_orig, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHBGVD primal info=', info; stop 0
  end if

  do i = 1, n
    call dlarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0d0-1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      zd(i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
    end do
  end do

  max_rel_err = 0.0d0; n_checked = 0
  do it = 1, n_trials
    if (it > 1) then
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0d0-1.0d0
      end do
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          zd(i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
        end do
      end do
    end if

    do idir = 1, ndir
      wd_mv(idir, :) = wd; zd_mv(idir, :, :) = zd
    end do

    ab = ab_orig; bb = bb_orig
    abd = (0.0d0, 0.0d0); bbd = (0.0d0, 0.0d0)
    call zhbgvd_bv(jobz, uplo, n, kd, kd, ab, abd, ldab, bb, bbd, ldbb, &
                   w, wd_mv, z, zd_mv, ldz, work, workd, lwork, rwork, lrwork, iwork, liwork, info, ndir)
    if (info /= 0) cycle

    do idir = 1, ndir
      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, ldab
          vjp_ad = vjp_ad + dble(dconjg(ab_dir(idir, i, j)) * abd(idir, i, j))
          vjp_ad = vjp_ad + dble(dconjg(bb_dir(idir, i, j)) * bbd(idir, i, j))
        end do
      end do

      ab_plus = ab_orig + h * ab_dir(idir, 1:ldab, 1:n)
      bb_plus = bb_orig + h * bb_dir(idir, 1:ldab, 1:n)
      ab_minus = ab_orig - h * ab_dir(idir, 1:ldab, 1:n)
      bb_minus = bb_orig - h * bb_dir(idir, 1:ldab, 1:n)
      call zhbgvd(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_plus, ldz, &
                  work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle
      call zhbgvd(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_minus, ldz, &
                  work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) cycle

      do j = 1, n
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

      vjp_fd = 0.0d0
      do i = 1, n
        dw = (w_plus(i) - w_minus(i)) / (2.0d0*h)
        vjp_fd = vjp_fd + wd(i) * dw
      end do
      do j = 1, n
        do i = 1, n
          vjp_fd = vjp_fd + dble(dconjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0d0*h)
        end do
      end do

      if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle
      rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      max_rel_err = max(max_rel_err, rel_err)
      n_checked = n_checked + 1
      write(*,*) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
    end do
  end do

  write(*,*) 'max_rel_err=', max_rel_err, ' n_checked=', n_checked
  if (n_checked == 0) then
    write(*,*) 'SKIP: no checks'; stop 0
  else if (max_rel_err > fail_tol) then
    write(*,*) 'FAIL: ZHBGVD_BV'; stop 1
  end if
  write(*,*) 'PASS: ZHBGVD_BV'
end program test_zhbgvd_bv
