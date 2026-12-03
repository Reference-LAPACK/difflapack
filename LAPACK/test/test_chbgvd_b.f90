! Test CHBGVD_B: reverse-mode generalized Hermitian banded D&C
program test_chbgvd_b
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none
  external :: chbgvd, chbgvd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, i, j, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ab(ldab, n), abd(ldab, n), bb(ldbb, n), bbd(ldbb, n)
  complex :: z(ldz, n), zd(ldz, n)
  real :: w(n), wd(n)
  complex :: work(lwork), workd(lwork)
  real :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)

  complex :: ab_orig(ldab, n), bb_orig(ldbb, n), z_orig(ldz, n)
  complex :: ab_dir(ldab, n), bb_dir(ldbb, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0e-3, fail_tol = 1.0e-1
  real :: vjp_ad, vjp_fd, dw, rel_err
  complex :: dot_prod
  complex :: B_full(n, n), Bz(n)
  complex :: A_full(n, n), A_dir_full(n, n), B_dir_full(n, n)
  integer :: k

  jobz = 'V'
  uplo_values(1) = 'L'; uplo_values(2) = 'U'

  iseed = (/3798, 3490, 3987, 257/)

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

  A_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = conjg(ab_orig(1+i-j, j))
    end do
  end do

  ab_dir = (0.0e0, 0.0e0); bb_dir = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_dir(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.2e0, (rval2(1)*2.0e0-1.0e0)*0.2e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bb_dir(i, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
    end do
    ab_dir(1, j) = cmplx(real(ab_dir(1, j)), 0.0e0)
    bb_dir(1, j) = cmplx(real(bb_dir(1, j)), 0.0e0)
  end do

  A_dir_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = ab_dir(1+i-j, j)
      A_dir_full(j, i) = conjg(ab_dir(1+i-j, j))
    end do
  end do

  B_dir_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      B_dir_full(i, j) = bb_dir(1+i-j, j)
      B_dir_full(j, i) = conjg(bb_dir(1+i-j, j))
    end do
  end do

  do i = 1, n
    call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0e0-1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      zd(i, j) = cmplx(rval1(1)*2.0e0-1.0e0, rval2(1)*2.0e0-1.0e0)
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing CHBGVD_B UPLO=', uplo

    ab_orig = (0.0e0, 0.0e0); bb_orig = (0.0e0, 0.0e0)
    ab_dir = (0.0e0, 0.0e0); bb_dir = (0.0e0, 0.0e0)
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

    call make_well_separated_banded_cp(ab_orig, ldab, n, kd, uplo)
    ab = ab_orig; bb = bb_orig
    call chbgvd(jobz, uplo, n, kd, kd, ab, ldab, bb, ldbb, w, z_orig, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHBGVD primal info=', info; cycle
    end if

    ab = ab_orig; bb = bb_orig
    abd = (0.0e0, 0.0e0); bbd = (0.0e0, 0.0e0)
    call chbgvd_b(jobz, uplo, n, kd, kd, ab, abd, ldab, bb, bbd, ldbb, &
                  w, wd, z, zd, ldz, work, workd, rwork, rworkd, lwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHBGVD_B info=', info; cycle
    end if

    vjp_ad = 0.0e0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + real(conjg(ab_dir(i, j)) * abd(i, j))
        vjp_ad = vjp_ad + real(conjg(bb_dir(i, j)) * bbd(i, j))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir; bb_plus = bb_orig + h * bb_dir
    ab_minus = ab_orig - h * ab_dir; bb_minus = bb_orig - h * bb_dir
    call chbgvd(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_plus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD+ info=', info_fd; cycle
    end if
    call chbgvd(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_minus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: FD- info=', info_fd; cycle
    end if

    do j = 1, n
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

    vjp_fd = 0.0e0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0e0*h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        vjp_fd = vjp_fd + real(conjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0e0*h)
      end do
    end do

    rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
    write(*,*) '  rel_err=', rel_err
    if (rel_err > fail_tol) then
      write(*,*) 'FAIL: CHBGVD_B'; stop 1
    end if
    write(*,*) '  PASS'
  end do
  write(*,*) 'All tests passed (CHBGVD_B)'
end program test_chbgvd_b

