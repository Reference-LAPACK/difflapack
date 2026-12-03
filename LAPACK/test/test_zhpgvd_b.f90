! Test ZHPGVD_B: reverse-mode generalized Hermitian packed D&C
program test_zhpgvd_b
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpgvd, zhpgvd_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, np = n*(n+1)/2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: itype, info, info_fd, i, j, k, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ap(np), apbar(np), bp(np), bpbar(np)
  complex*16 :: z(ldz, n), zd(ldz, n)
  double precision :: w(n), wd(n)
  complex*16 :: work(lwork), workd(lwork)
  double precision :: rwork(lrwork)
  integer :: iwork(liwork)

  complex*16 :: ap_orig(np), bp_orig(np), z_orig(ldz, n)
  complex*16 :: ap_dir(np), bp_dir(np)
  complex*16 :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  double precision :: vjp_ad, vjp_fd, dw, rel_err
  complex*16 :: dot_prod, B_full(n, n), Bz(n)

  itype = 1; jobz = 'V'; uplo = 'L'
  iseed = (/703, 53, 2388, 1257/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ap_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bp_orig(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
      if (i == j) then
        ap_orig(k) = dcmplx(dble(j)*3.0d0, 0.0d0)
        bp_orig(k) = dcmplx(2.0d0 + dble(j)*0.5d0, 0.0d0)
      end if
    end do
  end do

  B_full = (0.0d0, 0.0d0)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      B_full(i, j) = bp_orig(k)
      B_full(j, i) = dconjg(bp_orig(k))
    end do
  end do

  do k = 1, np
    call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
    ap_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
    call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
    bp_dir(k) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
  end do
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      if (i == j) then
        ap_dir(k) = dcmplx(dble(ap_dir(k)), 0.0d0)
        bp_dir(k) = dcmplx(dble(bp_dir(k)), 0.0d0)
      end if
    end do
  end do

  do i = 1, n
    call dlarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0d0-1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      zd(i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
    end do
  end do

  write(*,*) 'Testing ZHPGVD_B'

  call make_well_separated_packed_zp(ap_orig, n, uplo)
  ap = ap_orig; bp = bp_orig
  call zhpgvd(itype, jobz, uplo, n, ap, bp, w, z_orig, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHPGVD primal info=', info; stop 0
  end if

  ap = ap_orig; bp = bp_orig
  call zhpgvd_b(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, &
                work, workd, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: ZHPGVD_B info=', info; stop 0
  end if

  vjp_ad = 0.0d0
  do k = 1, np
    vjp_ad = vjp_ad + dble(dconjg(ap_dir(k)) * apbar(k))
    vjp_ad = vjp_ad + dble(dconjg(bp_dir(k)) * bpbar(k))
  end do

  ap_plus = ap_orig + h * ap_dir; bp_plus = bp_orig + h * bp_dir
  ap_minus = ap_orig - h * ap_dir; bp_minus = bp_orig - h * bp_dir
  call zhpgvd(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z_plus, ldz, &
              work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD+ info=', info_fd; stop 0
  end if
  call zhpgvd(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z_minus, ldz, &
              work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD- info=', info_fd; stop 0
  end if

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

  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  write(*,*) '  rel_err=', rel_err
  if (rel_err > fail_tol) then
    write(*,*) 'FAIL: ZHPGVD_B'; stop 1
  end if
  write(*,*) 'PASS: ZHPGVD_B'
end program test_zhpgvd_b
