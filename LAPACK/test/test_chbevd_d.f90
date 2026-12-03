! Test CHBEVD_D: forward-mode Hermitian banded D&C eigenvalue derivatives
program test_chbevd_d
  implicit none
  external :: chbevd, chbevd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, i, j
  integer :: iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ab(ldab, n), abd(ldab, n), z(ldz, n), zd(ldz, n)
  real :: w(n), wd(n)
  complex :: work(lwork), workd(lwork)
  real :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)

  complex :: ab_orig(ldab, n), abd_orig(ldab, n), z_orig(ldz, n)
  complex :: ab_fwd(ldab, n), z_fwd(ldz, n)
  complex :: ab_bwd(ldab, n), z_bwd(ldz, n)
  real :: w_fwd(n), w_bwd(n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0E-3
  real :: rel_err, max_err_w, max_err_z
  real :: cd_re, cd_im, ad_re, ad_im
  complex :: dot_prod
  logical :: has_large_errors
  complex :: A_full(n, n), A_dir_full(n, n)

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  iseed = (/268, 2393, 1441, 3691/)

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

  abd_orig = (0.0E0, 0.0E0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      abd_orig(i, j) = cmplx(rval1(1)*2.0E0-1.0E0, rval2(1)*2.0E0-1.0E0)
    end do
    abd_orig(1, j) = cmplx(real(abd_orig(1, j)), 0.0E0)
  end do

  A_dir_full = (0.0E0, 0.0E0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_dir_full(i, j) = abd_orig(1+i-j, j)
      A_dir_full(j, i) = conjg(abd_orig(1+i-j, j))
    end do
  end do

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) 'Testing CHBEVD_D UPLO=', uplo

    ab_orig = (0.0E0, 0.0E0); abd_orig = (0.0E0, 0.0E0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          abd_orig(1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          abd_orig(kd+1+i-j, j) = A_dir_full(i, j)
        end do
      end do
    end if

    ab = ab_orig
    call chbevd(jobz, uplo, n, kd, ab, ldab, w, z_orig, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: CHBEVD primal info=', info
      cycle
    end if

    ab = ab_orig; abd = abd_orig
    call chbevd_d(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
                  work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
    if (info == -301) then
      write(*,*) 'SKIP: Repeated eigenvalues'
      cycle
    end if
    if (info /= 0) then
      write(*,*) 'FAIL: CHBEVD_D info=', info
      stop 1
    end if

    max_err_w = 0.0E0; max_err_z = 0.0E0; has_large_errors = .false.

    ab_fwd = ab_orig + h * abd_orig
    call chbevd(jobz, uplo, n, kd, ab_fwd, ldab, w_fwd, z_fwd, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
    ab_bwd = ab_orig - h * abd_orig
    call chbevd(jobz, uplo, n, kd, ab_bwd, ldab, w_bwd, z_bwd, ldz, &
                work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)

    do j = 1, n
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i,j)) * z_fwd(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_fwd(:,j) = z_fwd(:,j) * conjg(dot_prod)/abs(dot_prod)
      dot_prod = (0.0E0, 0.0E0)
      do i = 1, n
        dot_prod = dot_prod + conjg(z_orig(i,j)) * z_bwd(i,j)
      end do
      if (abs(dot_prod) > 1.0E-10) z_bwd(:,j) = z_bwd(:,j) * conjg(dot_prod)/abs(dot_prod)
    end do

    do i = 1, n
      cd_re = (w_fwd(i) - w_bwd(i)) / (2.0E0*h)
      rel_err = abs(cd_re - wd(i)) / max(abs(wd(i)), 1.0E-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0E-1) has_large_errors = .true.
    end do
    do j = 1, n
      do i = 1, n
        cd_re = real(z_fwd(i,j) - z_bwd(i,j)) / (2.0E0*h)
        cd_im = aimag(z_fwd(i,j) - z_bwd(i,j)) / (2.0E0*h)
        ad_re = real(zd(i,j)); ad_im = aimag(zd(i,j))
        if (abs(ad_re) > 1.0E-3) then
          rel_err = abs(cd_re - ad_re) / abs(ad_re)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 5.0E-1) has_large_errors = .true.
        end if
        if (abs(ad_im) > 1.0E-3) then
          rel_err = abs(cd_im - ad_im) / abs(ad_im)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 5.0E-1) has_large_errors = .true.
        end if
      end do
    end do

    write(*,*) '  Max rel error (W):', max_err_w
    write(*,*) '  Max rel error (Z):', max_err_z
    if (has_large_errors) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
    write(*,*) '  PASS'
  end do
  write(*,*) 'All tests completed successfully'
end program test_chbevd_d
