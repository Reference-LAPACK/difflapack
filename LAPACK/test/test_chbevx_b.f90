! Test CHBEVX_B: reverse-mode standard Hermitian banded expert
program test_chbevx_b
  implicit none
  external :: chbevx, chbevx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ldq = n
  integer, parameter :: lwork = n
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, m, i, j, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ab(ldab, n), abd(ldab, n), z(ldz, n), zd(ldz, n)
  complex :: q(ldq, n)
  real :: w(n), wd(n), abstol
  complex :: work(lwork), workd(lwork)
  real :: rwork(7*n)
  integer :: iwork(5*n), ifail(n)

  complex :: ab_orig(ldab, n), z_orig(ldz, n), ab_dir(ldab, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n), m_fd

  real, parameter :: h = 1.0E-3, fail_tol = 1.0E-1
  real :: vjp_ad, vjp_fd, dw, rel_err
  complex :: dot_prod
  complex :: A_full(n, n), A_dir_full(n, n)

  jobz = 'V'; range = 'A'; abstol = 0.0E0
  uplo_values(1) = 'L'; uplo_values(2) = 'U'

  iseed = (/1818, 2616, 224, 2597/)

  ab_orig = (0.0E0, 0.0E0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = cmplx((rval1(1)*2.0E0-1.0E0)*0.1E0, (rval2(1)*2.0E0-1.0E0)*0.1E0)
    end do
    ab_orig(1, j) = cmplx(real(j)*3.0E0, 0.0E0)
  end do

  A_full = (0.0E0, 0.0E0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = conjg(ab_orig(1+i-j, j))
    end do
  end do

  ab_dir = (0.0E0, 0.0E0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_dir(i, j) = cmplx((rval1(1)*2.0E0-1.0E0)*0.2E0, (rval2(1)*2.0E0-1.0E0)*0.2E0)
    end do
    ab_dir(1, j) = cmplx(real(ab_dir(1, j)), 0.0E0)
  end do

  A_dir_full = (0.0E0, 0.0E0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = conjg(ab_dir(1+i-j, j))
    end do
  end do

  do i = 1, n
    call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0E0-1.0E0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      zd(i, j) = cmplx(rval1(1)*2.0E0-1.0E0, rval2(1)*2.0E0-1.0E0)
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing CHBEVX_B UPLO=', uplo

    ab_orig = (0.0E0, 0.0E0); ab_dir = (0.0E0, 0.0E0)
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
    call chbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                0.0E0, 0.0E0, 1, n, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHBEVX primal info=', info; cycle
    end if

    ab = ab_orig; abd = (0.0E0, 0.0E0)
    call chbevx_b(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, &
                  0.0E0, 0.0E0, 1, n, abstol, m, w, wd, z, zd, ldz, &
                  work, workd, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHBEVX_B info=', info; cycle
    end if

    vjp_ad = 0.0E0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + real(conjg(ab_dir(i, j)) * abd(i, j))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir
    call chbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q, ldq, &
                0.0E0, 0.0E0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD+ info=', info_fd; cycle
    end if
    call chbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q, ldq, &
                0.0E0, 0.0E0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
                work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD- info=', info_fd; cycle
    end if

    do j = 1, m
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i,j)) * z_plus(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_plus(:,j) = z_plus(:,j) * conjg(dot_prod)/abs(dot_prod)
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i,j)) * z_minus(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_minus(:,j) = z_minus(:,j) * conjg(dot_prod)/abs(dot_prod)
    end do

    vjp_fd = 0.0E0
    do i = 1, m
      dw = (w_plus(i) - w_minus(i)) / (2.0E0*h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, m
      do i = 1, n
        vjp_fd = vjp_fd + real(conjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0E0*h)
      end do
    end do

    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0E-12)
    write(*,*) '  rel_err=', rel_err
    if (rel_err > fail_tol) then
      write(*,*) 'FAIL: CHBEVX_B'; stop 1
    end if
    write(*,*) '  PASS'
  end do

  write(*,*) 'All tests passed (CHBEVX_B)'
end program test_chbevx_b
