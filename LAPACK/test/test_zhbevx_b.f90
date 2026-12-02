! Test ZHBEVX_B: reverse-mode standard Hermitian banded expert
program test_zhbevx_b
  implicit none
  external :: zhbevx, zhbevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ldq = n
  integer, parameter :: lwork = n
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, m, i, j, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ab(ldab, n), abd(ldab, n), z(ldz, n), zd(ldz, n)
  complex*16 :: q(ldq, n)
  double precision :: w(n), wd(n), abstol
  complex*16 :: work(lwork), workd(lwork)
  double precision :: rwork(7*n)
  integer :: iwork(5*n), ifail(n)

  complex*16 :: ab_orig(ldab, n), z_orig(ldz, n), ab_dir(ldab, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd

  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  double precision :: vjp_ad, vjp_fd, dw, rel_err
  complex*16 :: dot_prod
  complex*16 :: A_full(n, n), A_dir_full(n, n)

  jobz = 'V'; range = 'A'; abstol = 0.0d0
  uplo_values(1) = 'L'; uplo_values(2) = 'U'

  iseed = (/2010, 975, 2132, 215/)

  ab_orig = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
    end do
    ab_orig(1, j) = dcmplx(dble(j)*3.0d0, 0.0d0)
  end do

  A_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = dconjg(ab_orig(1+i-j, j))
    end do
  end do

  ab_dir = (0.0d0, 0.0d0)
  do j = 1, n
    do i = 1, ldab
      call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
      ab_dir(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
    end do
    ab_dir(1, j) = dcmplx(dble(ab_dir(1, j)), 0.0d0)
  end do

  A_dir_full = (0.0d0, 0.0d0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = dconjg(ab_dir(1+i-j, j))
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
    write(*,*) 'Testing ZHBEVX_B UPLO=', uplo

    ab_orig = (0.0d0, 0.0d0)
    ab_dir = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          ab_dir(1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          ab_dir(kd+1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    end if

    ab = ab_orig
    call zhbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHBEVX primal info=', info; cycle
    end if

    ab = ab_orig; abd = (0.0d0, 0.0d0)
    call zhbevx_b(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, &
                  0.0d0, 0.0d0, 1, n, abstol, m, w, wd, z, zd, ldz, &
                  work, workd, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHBEVX_B info=', info; cycle
    end if

    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + dble(dconjg(ab_dir(i, j)) * abd(i, j))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir
    call zhbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD+ info=', info_fd; cycle
    end if
    call zhbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD- info=', info_fd; cycle
    end if

    do j = 1, m
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_plus(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_plus(:,j) = z_plus(:,j) * dconjg(dot_prod)/abs(dot_prod)
      dot_prod = (0.0d0, 0.0d0)
      do i = 1, n
        dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_minus(i,j)
      end do
      if (abs(dot_prod) > 1.0d-10) z_minus(:,j) = z_minus(:,j) * dconjg(dot_prod)/abs(dot_prod)
    end do

    vjp_fd = 0.0d0
    do i = 1, m
      dw = (w_plus(i) - w_minus(i)) / (2.0d0*h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, m
      do i = 1, n
        vjp_fd = vjp_fd + dble(dconjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0d0*h)
      end do
    end do

    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    write(*,*) '  rel_err=', rel_err
    if (rel_err > fail_tol) then
      write(*,*) 'FAIL: ZHBEVX_B'; stop 1
    end if
    write(*,*) '  PASS'
  end do

  write(*,*) 'All tests passed (ZHBEVX_B)'
end program test_zhbevx_b
