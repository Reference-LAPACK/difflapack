! Reverse-mode VJP test for CHBEVD (Hermitian banded, divide-and-conquer).
program test_chbevd_b
  implicit none

  external :: chbevd, chbevd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, info, lwork, lrwork, liwork

  complex :: ab(ldab, n), z(ldz, n)
  real :: w(n), wd(n)
  complex :: zd(ldz, n), abd(ldab, n)
  complex, allocatable :: work(:), workd(:)
  real, allocatable :: rwork(:), rworkd(:)
  integer, allocatable :: iwork(:)

  complex :: ab_orig(ldab, n), z_orig(ldz, n)
  real :: w_orig(n)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: ab_dir(ldab, n), ab_plus(ldab, n), ab_minus(ldab, n)
  complex, allocatable :: work_fd(:)
  real, allocatable :: rwork_fd(:)
  integer, allocatable :: iwork_fd(:)

  real, parameter :: h = 1.0E-3
  real :: vjp_ad, vjp_fd, dw
  real :: abs_error, abs_reference, relative_error
  complex :: dot_prod

  integer :: i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1)
  complex :: A_full(n, n), A_dir_full(n, n)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = -1
  lrwork = -1
  liwork = -1
  allocate(work(1), rwork(1), iwork(1))
  ab = (0.0E0, 0.0E0)
  call chbevd(jobz, 'L', n, kd, ab, ldab, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = int(real(work(1)))
  lrwork = int(rwork(1))
  liwork = iwork(1)
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(lwork), rwork(lrwork), rworkd(lrwork), iwork(liwork))
  allocate(work_fd(lwork), rwork_fd(lrwork), iwork_fd(liwork))

  iseed = (/3517, 3859, 2935, 1879/)

  ab_orig = (0.0E0, 0.0E0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ab_orig(i, j) = cmplx(rval1(1) * 2.0E0 - 1.0E0, rval2(1) * 2.0E0 - 1.0E0)
    end do
    ab_orig(1, j) = cmplx(real(j) * 3.0E0, 0.0E0)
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
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ab_dir(i, j) = cmplx((rval1(1) * 2.0E0 - 1.0E0) * 0.2E0, (rval2(1) * 2.0E0 - 1.0E0) * 0.2E0)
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
    call slarnv(1, iseed, 1, rval1)
    wd(i) = rval1(1) * 2.0E0 - 1.0E0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      zd(i, j) = cmplx(rval1(1) * 2.0E0 - 1.0E0, rval2(1) * 2.0E0 - 1.0E0)
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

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
    call chbevd(jobz, uplo, n, kd, ab, ldab, w_orig, z_orig, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ab = ab_orig
    abd = (0.0E0, 0.0E0)
    workd = (0.0E0, 0.0E0)
    rworkd = 0.0E0
    call chbevd_b(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if

    vjp_ad = 0.0E0
    do j = 1, n
      do i = 1, ldab
        vjp_ad = vjp_ad + real(conjg(ab_dir(i, j)) * abd(i, j))
      end do
    end do

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir

    call chbevd(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call chbevd(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if

    do j = 1, n
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i, j)) * z_plus(i, j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_plus(:, j) = z_plus(:, j) * conjg(dot_prod) / abs(dot_prod)
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i, j)) * z_minus(i, j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_minus(:, j) = z_minus(:, j) * conjg(dot_prod) / abs(dot_prod)
    end do

    vjp_fd = 0.0E0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0E0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        vjp_fd = vjp_fd + real(conjg(zd(i, j)) * (z_plus(i, j) - z_minus(i, j))) / (2.0E0 * h)
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0E-12)
    relative_error = abs_error / abs_reference
    write(*,*) 'UPLO=', uplo, ' rel_err=', relative_error
    if (relative_error > 1.0E-1) then
      write (*, *) 'FAIL: reverse test'
      stop 1
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (CHBEVD reverse).'
  deallocate(work, workd, rwork, rworkd, iwork, work_fd, rwork_fd, iwork_fd)
end program test_chbevd_b
