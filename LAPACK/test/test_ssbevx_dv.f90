! Test program for SSBEVX vector forward mode (SSBEVX_DV)
! Symmetric band expert (range='I'). Validates vs central finite differences.
program test_ssbevx_dv
  use test_precheck_common, only: make_well_separated_banded_sp
  implicit none
  external :: ssbevx, ssbevx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldq = n, ldz = n, ndir = 2
  integer, parameter :: il = 1, iu = n, lwork = 7*n
  character :: jobz, range, uplo
  integer :: info, m, idir, i, j, iseed(4), ifail(n), iwork(5*n)
  real :: ab(ldab, n), abd(ndir, ldab, n), q(ldq, n), qd(ndir, ldq, n)
  real :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, ldz, n)
  real :: work(lwork), workd(ndir, lwork)
  real :: vl, vu
  real :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  real :: ab_plus(ldab, n), ab_minus(ldab, n)
  real :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  real :: work_fd(lwork)
  integer :: info_fd, m_fd, ifail_fd(n)
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  vl = 0.0e0
  vu = 0.0e0
  iseed = (/708, 2088, 1536, 381/)

  ab = 0.0e0
  do j = 1, n
    do i = 1, min(ldab, 1 + n - j)
      call slarnv(1, iseed, 1, ab(i, j))
      ab(i, j) = (ab(i, j) * 2.0e0 - 1.0e0) * 0.1
    end do
    if (1 <= ldab) ab(1, j) = 1.0e0 * j
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call slarnv(1, iseed, 1, abd(idir, i, j))
        abd(idir, i, j) = abd(idir, i, j) * 2.0e0 - 1.0e0
      end do
    end do
  end do
  ab_orig = ab
  call make_well_separated_banded_sp(ab_orig, ldab, n, kd, uplo)
  abd_dir = abd
  ab = ab_orig

  call ssbevx_dv(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, vl, vu, il, iu, 0.0e0, m, &
    w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < 1) then
    write(*,*) 'FAIL: SSBEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0e0
    max_err_z = 0.0e0
    ab_plus = ab_orig + 1.0e-3 * abd_dir(idir, 1:ldab, 1:n)
    call ssbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q, ldq, vl, vu, il, iu, 0.0e0, m_fd, &
      w_fwd, z_fwd, ldz, work_fd, iwork, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd /= m) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd, ' m = ', m_fd
      stop 1
    end if
    ab_minus = ab_orig - 1.0e-3 * abd_dir(idir, 1:ldab, 1:n)
    call ssbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q, ldq, vl, vu, il, iu, 0.0e0, m_fd, &
      w_bwd, z_bwd, ldz, work_fd, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    do j = 1, m
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0e0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0e0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do
    do i = 1, m
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0e-3)
      ad_result = wd(idir, i)
      if (abs(ad_result) < 1.0e-8) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0e-1) has_large_errors = .true.
    end do
    do j = 1, m
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0e-3)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 5.0e-1) has_large_errors = .true.
      end do
    end do
    if (has_large_errors) then
      write(*,*) 'WARN: idir=', idir, ' max_err_w=', max_err_w, ' max_err_z=', max_err_z
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w; write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
end program test_ssbevx_dv
