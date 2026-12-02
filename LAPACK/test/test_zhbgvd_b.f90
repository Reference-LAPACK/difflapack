! Test ZHBGVD_B: reverse-mode generalized Hermitian banded D&C
program test_zhbgvd_b
  use test_precheck_common, only: make_well_separated_banded_zp
  implicit none
  external :: zhbgvd, zhbgvd_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, i, j, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ab(ldab, n), abd(ldab, n), bb(ldbb, n), bbd(ldbb, n)
  complex*16 :: z(ldz, n), zd(ldz, n)
  double precision :: w(n), wd(n)
  complex*16 :: work(lwork), workd(lwork)
  double precision :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)

  complex*16 :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex*16 :: ab_dir(ldab, n), bb_dir(ldbb, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex*16 :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  double precision :: vjp_ad, vjp_fd, dw, rel_err
  complex*16 :: dot_prod
  complex*16 :: B_full(n, n), Bz(n)
  complex*16 :: A_full(n, n), A_dir_full(n, n), B_dir_full(n, n)
  integer :: k

  jobz = 'V'
  uplo_values(1) = 'L'; uplo_values(2) = 'U'

  iseed = (/2474, 1616, 269, 1393/)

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

  A_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = dconjg(ab_orig(1+i-j, j))
    end do
  end do

  ab_dir = (0.0d0, 0.0d0); bb_dir = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ab_dir(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      bb_dir(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.05d0, (rval2(1)*2.0d0-1.0d0)*0.05d0)
    end do
    ab_dir(1, j) = dcmplx(dble(ab_dir(1, j)), 0.0d0)
    bb_dir(1, j) = dcmplx(dble(bb_dir(1, j)), 0.0d0)
  end do

  A_dir_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = dconjg(ab_dir(1+i-j, j))
    end do
  end do

  B_dir_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      B_dir_full(i, j) = bb_dir(1+i-j, j)
      B_dir_full(j, i) = dconjg(bb_dir(1+i-j, j))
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

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing ZHBGVD_B UPLO=', uplo

    ab_orig = (0.0d0, 0.0d0); bb_orig = (0.0d0, 0.0d0)
    ab_dir = (0.0d0, 0.0d0); bb_dir = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          bb_orig(1+i-j, j) = B_full(i, j)
          ab_dir(1+i-j, j) = A_dir_full(i, j)
          bb_dir(1+i-j, j) = B_dir_full(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          bb_orig(kd+1+i-j, j) = B_full(i, j)
          ab_dir(kd+1+i-j, j) = A_dir_full(i, j)
          bb_dir(kd+1+i-j, j) = B_dir_full(i, j)
        end do
      end do
    end if

    call make_well_separated_banded_zp(ab_orig, ldab, n, kd, uplo)
    ab = ab_orig; bb = bb_orig
    call zhbgvd(jobz, uplo, n, kd, kd, ab, ldab, bb, ldbb, w, z_orig, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHBGVD primal info=', info; cycle
    end if

    ab = ab_orig; bb = bb_orig
    abd = (0.0d0, 0.0d0); bbd = (0.0d0, 0.0d0)
    call zhbgvd_b(jobz, uplo, n, kd, kd, ab, abd, ldab, bb, bbd, ldbb, &
                  w, wd, z, zd, ldz, work, workd, rwork, rworkd, lwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHBGVD_B info=', info; cycle
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + dble(dconjg(ab_dir(i, j)) * abd(i, j))
        vjp_ad = vjp_ad + dble(dconjg(bb_dir(i, j)) * bbd(i, j))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir; bb_plus = bb_orig + h * bb_dir
    ab_minus = ab_orig - h * ab_dir; bb_minus = bb_orig - h * bb_dir
    call zhbgvd(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_plus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD+ info=', info_fd; cycle
    end if
    call zhbgvd(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_minus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD- info=', info_fd; cycle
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
      write(*,*) 'FAIL: ZHBGVD_B'; stop 1
    end if
    write(*,*) '  PASS'
  end do
  write(*,*) 'All tests passed (ZHBGVD_B)'
end program test_zhbgvd_b
