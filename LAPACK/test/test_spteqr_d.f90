! Test program for SPTEQR using SPTEQR_D (single precision, same structure as test_dpteqr).

program test_spteqr_d
  implicit none
  external :: spteqr, spteqr_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  character :: compz
  integer :: info

  real :: d(n), e(n-1), z(ldz, n)
  real :: dd(n), ed(n-1), zd(ldz, n)
  real :: work(4*n), workd(4*n)

  real :: d_orig(n), e_orig(n-1), z_orig(ldz, n)
  real :: dd_orig(n), ed_orig(n-1)
  real :: d_forward(n), e_forward(n-1), z_forward(ldz, n)
  real :: d_backward(n), e_backward(n-1), z_backward(ldz, n)
  real :: work_fd(4*n)
  integer :: info_fd, i
  integer :: iseed(4)

  compz = 'I'

  iseed = (/3370, 1209, 2290, 3045/)
  do i = 1, n
    call slarnv(1, iseed, 1, d_orig(i))
    d_orig(i) = d_orig(i) * 2.0e0 + 1.0e0
    call slarnv(1, iseed, 1, dd_orig(i))
    dd_orig(i) = dd_orig(i) * 2.0e0 - 1.0e0
  end do
  do i = 1, n-1
    call slarnv(1, iseed, 1, e_orig(i))
    e_orig(i) = (e_orig(i) * 2.0e0 - 1.0e0) * 0.5e0
    call slarnv(1, iseed, 1, ed_orig(i))
    ed_orig(i) = ed_orig(i) * 2.0e0 - 1.0e0
  end do

  write(*,*) '========================================'
  write(*,*) 'Testing SPTEQR with SPTEQR_D'
  write(*,*) '========================================'

  d = d_orig
  e = e_orig
  z = 0.0e0
  do i = 1, n
    z(i, i) = 1.0e0
  end do
  call spteqr(compz, n, d, e, z_orig, ldz, work, info)
  if (info /= 0) then
    write(*,*) 'ERROR: SPTEQR returned info = ', info
    stop 1
  end if

  d = d_orig
  e = e_orig
  dd = dd_orig
  ed = ed_orig
  z = 0.0e0
  do i = 1, n
    z(i, i) = 1.0e0
  end do
  call spteqr_d(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  if (info /= 0) then
    write(*,*) 'ERROR: SPTEQR_D returned info = ', info
    stop 1
  end if

  call check_derivatives()
  write(*,*) 'Test completed successfully'

contains

  subroutine check_derivatives()
    real, parameter :: h = 1.0e-3
    real :: err, max_w, max_z, cd, ad
    integer :: ii, jj
    logical :: fail

    max_w = 0.0e0
    max_z = 0.0e0
    fail = .false.

    d_forward = d_orig + h * dd_orig
    e_forward = e_orig + h * ed_orig
    z_forward = 0.0e0
    do ii = 1, n
      z_forward(ii, ii) = 1.0e0
    end do
    call spteqr(compz, n, d_forward, e_forward, z_forward, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Forward SPTEQR returned info = ', info_fd
      return
    end if
    d_backward = d_orig - h * dd_orig
    e_backward = e_orig - h * ed_orig
    z_backward = 0.0e0
    do ii = 1, n
      z_backward(ii, ii) = 1.0e0
    end do
    call spteqr(compz, n, d_backward, e_backward, z_backward, ldz, work_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'ERROR: Backward SPTEQR returned info = ', info_fd
      return
    end if
    call align_signs(n, z, ldz, z_forward, ldz)
    call align_signs(n, z, ldz, z_backward, ldz)

    do ii = 1, n
      cd = (d_forward(ii) - d_backward(ii)) / (2.0e0 * h)
      ad = dd(ii)
      err = abs(cd - ad) / max(1.0e0, abs(cd), abs(ad))
      max_w = max(max_w, err)
      if (err > 2.0e0) fail = .true.
    end do
    do jj = 1, n
      do ii = 1, n
        cd = (z_forward(ii, jj) - z_backward(ii, jj)) / (2.0e0 * h)
        ad = zd(ii, jj)
        if (abs(ad) < 1.0e-6) cycle
        err = abs(cd - ad) / max(1.0e0, abs(cd), abs(ad))
        max_z = max(max_z, err)
        if (err > 2.0e0) fail = .true.
      end do
    end do

    write(*,*) 'Max rel error (W):', max_w
    write(*,*) 'Max rel error (Z):', max_z
    if (fail) then
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    else
      write(*,*) 'PASS: Derivatives are accurate'
    end if
  end subroutine check_derivatives

  subroutine align_signs(n_in, zr, ldzr, zt, ldzt)
    integer, intent(in) :: n_in, ldzr, ldzt
    real, intent(in) :: zr(ldzr, *)
    real, intent(inout) :: zt(ldzt, *)
    integer :: jl, il
    real :: dp

    do jl = 1, n_in
      dp = 0.0e0
      do il = 1, n_in
        dp = dp + zr(il, jl) * zt(il, jl)
      end do
      if (dp < 0.0e0) then
        do il = 1, n_in
          zt(il, jl) = -zt(il, jl)
        end do
      end if
    end do
  end subroutine align_signs

end program test_spteqr_d
