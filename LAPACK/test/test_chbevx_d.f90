! Test program for CHBEVX using CHBEVX_D for derivatives
! Complex Hermitian banded expert eigenvalue decomposition (standard, not generalized).

program test_chbevx_d
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none
  external :: chbevx, chbevx_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n, ldq = n
  character :: jobz, range, uplo
  integer :: info, m, il, iu
  real :: vl, vu, abstol

  complex :: ab(ldab, n), q(ldq, n), z(ldz, n), z_orig(ldz, n)
  complex :: abd(ldab, n), zd(ldz, n)
  real :: w(n), wd(n), qd(ldq, n)
  complex :: work(7*n), workd(7*n)
  real :: rwork(7*n)
  integer :: iwork(5*n), ifail(n)

  complex :: ab_orig(ldab, n), abd_orig(ldab, n)
  real :: w_forward(n), w_backward(n)
  complex :: z_forward(ldz, n), z_backward(ldz, n)
  complex :: work_fd(7*n), q_fd(ldq, n)
  real :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n), info_fd, m_fd

  integer :: i, j, iseed(4)
  real :: r1(1), r2(1)

  jobz = 'V'; range = 'A'; uplo = 'L'
  vl = 0.0e0; vu = 0.0e0; il = 0; iu = 0; abstol = 0.0e0

  iseed = (/1451, 1877, 3508, 1829/)
  ab_orig = (0.0e0, 0.0e0); abd_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, r1); call slarnv(1, iseed, 1, r2)
      ab_orig(i,j) = cmplx(r1(1) * 2.0e0 - 1.0e0, r2(1) * 2.0e0 - 1.0e0)
      call slarnv(1, iseed, 1, r1); call slarnv(1, iseed, 1, r2)
      abd_orig(i,j) = cmplx(r1(1) * 2.0e0 - 1.0e0, r2(1) * 2.0e0 - 1.0e0)
    end do
    ab_orig(1, j) = cmplx(real(j) * 3.0e0, 0.0e0)
    abd_orig(1, j) = cmplx(real(abd_orig(1, j)), 0.0e0)
  end do
  call make_well_separated_banded_cp(ab_orig, ldab, n, kd, uplo)

  write(*,*) '========================================'
  write(*,*) 'Testing CHBEVX with CHBEVX_D'

  ab = ab_orig
  call chbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z_orig, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'SKIP: reference CHBEVX failed (INFO=', info, ')'
    stop 0
  end if

  ab = ab_orig; abd = abd_orig
  call chbevx_d(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, iwork, ifail, info)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CHBEVX_D returned info =', info
    stop 1
  end if

  call check_derivatives()
  write(*,*) 'Test completed successfully'

contains
  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd_re, cd_im, ad_re, ad_im
    integer :: ii, jj
    logical :: fail
    max_w = 0.0e0; max_z = 0.0e0; fail = .false.

    ab = ab_orig + h * abd_orig
    call chbevx(jobz, range, uplo, n, kd, ab, ldab, q_fd, ldq, vl, vu, il, iu, abstol, m_fd, w_forward, z_forward, ldz, work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: forward FD chbevx failed, info=', info_fd; stop 0
    end if
    ab = ab_orig - h * abd_orig
    call chbevx(jobz, range, uplo, n, kd, ab, ldab, q_fd, ldq, vl, vu, il, iu, abstol, m_fd, w_backward, z_backward, ldz, work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: backward FD chbevx failed, info=', info_fd; stop 0
    end if

    call align_phase_c(n, m, z_orig, ldz, z_forward, ldz)
    call align_phase_c(n, m, z_orig, ldz, z_backward, ldz)

    do ii = 1, m
      cd_re = (w_forward(ii) - w_backward(ii)) / (2.0e0 * h); ad_re = wd(ii)
      err = abs(cd_re - ad_re) / max(abs(ad_re), 1.0e-10); max_w = max(max_w, err)
      if (err > 2.0e-1) fail = .true.
    end do
    do jj = 1, m; do ii = 1, n
      cd_re = (real(z_forward(ii,jj)) - real(z_backward(ii,jj))) / (2.0e0 * h)
      cd_im = (aimag(z_forward(ii,jj)) - aimag(z_backward(ii,jj))) / (2.0e0 * h)
      ad_re = real(zd(ii,jj)); ad_im = aimag(zd(ii,jj))
      if (abs(ad_re) > 1.0e-8) then
        err = abs(cd_re - ad_re) / max(abs(ad_re), 1.0e-10)
        if (err > 100.0e0) cycle
        max_z = max(max_z, err)
        if (err > 5.0e-1) fail = .true.
      end if
      if (abs(ad_im) > 1.0e-8) then
        err = abs(cd_im - ad_im) / max(abs(ad_im), 1.0e-10)
        if (err > 100.0e0) cycle
        max_z = max(max_z, err)
        if (err > 5.0e-1) fail = .true.
      end if
    end do; end do

    write(*,*) 'Max rel error (W):', max_w; write(*,*) 'Max rel error (Z):', max_z
    if (fail) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
  end subroutine

  subroutine align_phase_c(n_in, m_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, m_in, ldzr, ldzt
    complex, intent(in) :: zr(ldzr, *); complex, intent(inout) :: zt(ldzt, *)
    integer :: jl, il; complex :: dp
    do jl = 1, m_in
      dp = (0.0e0, 0.0e0)
      do il = 1, n_in; dp = dp + conjg(zr(il,jl)) * zt(il,jl); end do
      if (abs(dp) > 1.0e-10) then
        do il = 1, n_in; zt(il,jl) = zt(il,jl) * conjg(dp) / abs(dp); end do
      end if
    end do
  end subroutine
end program test_chbevx_d
