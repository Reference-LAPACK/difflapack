! Test CHBEVD_BV: vector reverse-mode Hermitian banded D&C
program test_chbevd_bv
  implicit none
  external :: chbevd, chbevd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ndir = 2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  integer, parameter :: n_trials = 3
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, idir, it, i, j, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ab(ldab, n), z(ldz, n)
  real :: w(n)
  complex :: abd(ndir, ldab, n)
  real :: wd(n), wd_mv(ndir, n)
  complex :: zd(ldz, n), zd_mv(ndir, ldz, n)
  complex :: work(lwork), workd(ndir, lwork)
  real :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)

  complex :: ab_orig(ldab, n), z_orig(ldz, n)
  complex :: ab_dir(ndir, ldab, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0E-3, fail_tol = 2.0E-1
  real :: vjp_ad, vjp_fd, dw, rel_err, max_rel_err
  complex :: dot_prod
  logical :: suite_all, uplo_pass
  integer :: n_checked

  jobz = 'V'
  uplo_values(1) = 'L'; uplo_values(2) = 'U'
  suite_all = .true.

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.
    write(*,*) 'Testing CHBEVD_BV UPLO=', uplo

    iseed = (/4039, MOD(4015+(42 + uplo_idx)*7, 4096), MOD(468+(42 + uplo_idx)*13, 4096), 2*MOD(503+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0E0, 0.0E0)
    do j = 1, n
      do i = 1, ldab
        call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
        ab_orig(i, j) = cmplx((rval1(1)*2.0E0-1.0E0)*0.1E0, (rval2(1)*2.0E0-1.0E0)*0.1E0)
      end do
      ab_orig(1, j) = cmplx(real(j)*3.0E0, 0.0E0)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, ldab
          call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
          ab_dir(idir, i, j) = cmplx((rval1(1)*2.0E0-1.0E0)*0.2E0, (rval2(1)*2.0E0-1.0E0)*0.2E0)
        end do
        ab_dir(idir, 1, j) = cmplx(real(ab_dir(idir, 1, j)), 0.0E0)
      end do
    end do

    ab = ab_orig
    call chbevd(jobz, uplo, n, kd, ab, ldab, w, z_orig, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP UPLO=', uplo, ': primal info=', info
      cycle
    end if

    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1)*2.0E0-1.0E0
    end do
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
        zd(i, j) = cmplx(rval1(1)*2.0E0-1.0E0, rval2(1)*2.0E0-1.0E0)
      end do
    end do

    max_rel_err = 0.0E0; n_checked = 0
    do it = 1, n_trials
      if (it > 1) then
        do i = 1, n
          call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0E0-1.0E0
        end do
        do j = 1, n
          do i = 1, n
            call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
            zd(i, j) = cmplx(rval1(1)*2.0E0-1.0E0, rval2(1)*2.0E0-1.0E0)
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd; zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig; abd = (0.0E0, 0.0E0)
      call chbevd_bv(jobz, uplo, n, kd, ab, abd, ldab, w, wd_mv, z, zd_mv, ldz, &
                     work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0E0
        do j = 1, n
          do i = 1, ldab
            vjp_ad = vjp_ad + real(conjg(ab_dir(idir, i, j)) * abd(idir, i, j))
          end do
        end do

        ab_plus = ab_orig + h * ab_dir(idir, 1:ldab, 1:n)
        ab_minus = ab_orig - h * ab_dir(idir, 1:ldab, 1:n)
        call chbevd(jobz, uplo, n, kd, ab_plus, ldab, w_plus, z_plus, ldz, &
                    work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
        if (info_fd /= 0) cycle
        call chbevd(jobz, uplo, n, kd, ab_minus, ldab, w_minus, z_minus, ldz, &
                    work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
        if (info_fd /= 0) cycle

        do j = 1, n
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
        do i = 1, n
          dw = (w_plus(i) - w_minus(i)) / (2.0E0*h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do
        do j = 1, n
          do i = 1, n
            vjp_fd = vjp_fd + real(conjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0E0*h)
          end do
        end do

        if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle
        rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 0.01E0)
        max_rel_err = max(max_rel_err, rel_err)
        n_checked = n_checked + 1
        write(*,*) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
      end do
    end do

    write(*,*) 'UPLO=', uplo, ' max_rel_err=', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write(*,*) 'SKIP UPLO=', uplo
    else if (max_rel_err > fail_tol) then
      write(*,*) 'FAIL UPLO=', uplo
    else
      uplo_pass = .true.
      write(*,*) 'PASS UPLO=', uplo
    end if
    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write(*,*) 'PASS (CHBEVD_BV all UPLO)'
  else
    write(*,*) 'FAIL (CHBEVD_BV)'
    stop 1
  end if
end program test_chbevd_bv
