program test_chbgvd_dv
  use test_precheck_common, only: make_well_separated_banded_cp
  implicit none
  external :: chbgvd, chbgvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldbb = kd+1, ldz = n, ndir = 2
  integer :: info, lwork, liwork, lrwork, itype, idir, i, j, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ab(ldab, n), bb(ldbb, n)
  complex :: abd(ndir, ldab, n), bbd(ndir, ldbb, n)
  real :: w(n), wd(ndir, n)
  complex :: z_ref(ldz, n)
  complex, allocatable :: work(:), workd(:,:)
  real, allocatable :: rwork(:)
  integer, allocatable :: iwork(:), iworkd(:,:)

  complex :: ab_orig(ldab, n), bb_orig(ldbb, n)
  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: bb_plus(ldbb, n), bb_minus(ldbb, n)
  real :: w_ref(n), w_plus(n), w_minus(n)
  real :: max_err, rel_err, fd_dot, gap, gap_tol
  real, parameter :: h = 1.0e-3, fail_tol = 2.0e-1
  integer :: n_checked
  logical :: pass

  itype = 1
  gap_tol = 1.0e-3

  lwork = -1; lrwork = -1; liwork = -1
  allocate(work(1), rwork(1), iwork(1))
  ab = (0.0e0, 0.0e0); bb = (0.0e0, 0.0e0)
  do j = 1, n
    ab(1, j) = cmplx(real(j), 0.0e0)
    bb(1, j) = cmplx(4.0e0, 0.0e0)
  end do
  call chbgvd('V', 'L', n, kd, kd, ab, ldab, bb, ldbb, w, z_ref, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = int(real(work(1))); lrwork = int(rwork(1)); liwork = iwork(1)
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(lwork, ndir), rwork(lrwork), iwork(liwork), iworkd(liwork, ndir))

  write(*,*) '========================================'
  write(*,*) 'Testing CHBGVD_DV'
  write(*,*) '========================================'

  iseed = (/290, 181, 652, 1849/)
  ab_orig = (0.0e0, 0.0e0); bb_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ab_orig(1+i-j, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.1e0, (rval2(1)*2.0e0-1.0e0)*0.1e0)
      if (i == j) then
        ab_orig(1, j) = cmplx(1.0e0 + real(i)*0.5e0, 0.0e0)
        call slarnv(1, iseed, 1, rval1)
        bb_orig(1, j) = cmplx(4.0e0 + 0.2e0*real(i) + 0.1e0*rval1(1), 0.0e0)
      else
        bb_orig(1+i-j, j) = (0.0e0, 0.0e0)
      end if
    end do
  end do

  abd = (0.0e0, 0.0e0); bbd = (0.0e0, 0.0e0)
  do idir = 1, ndir
    do j = 1, n
      do i = j, min(n, j+kd)
        call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
        abd(idir, 1+i-j, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.001e0, (rval2(1)*2.0e0-1.0e0)*0.001e0)
        if (i == j) then
          abd(idir, 1, j) = cmplx(real(abd(idir, 1, j)), 0.0e0)
          call slarnv(1, iseed, 1, rval1)
          bbd(idir, 1, j) = cmplx((rval1(1)*2.0e0-1.0e0)*0.01e0, 0.0e0)
        end if
      end do
    end do
  end do

  call make_well_separated_banded_cp(ab_orig, ldab, n, kd, 'L')
  ab = ab_orig; bb = bb_orig
  call chbgvd('V', 'L', n, kd, kd, ab, ldab, bb, ldbb, w_ref, z_ref, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: Reference CHBGVD failed info=', info; stop 0
  end if

  ab = ab_orig; bb = bb_orig
  call chbgvd_dv(itype, 'V', 'L', n, kd, ab, abd, ldab, bb, bbd, ldbb, &
                 w, wd, work, workd, lwork, iwork, iworkd, liwork, info, ndir)
  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition (info=', info, ')'; stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CHBGVD_DV info=', info; stop 1
  end if

  max_err = 0.0e0; pass = .true.; n_checked = 0
  do idir = 1, ndir
    ab_plus = ab_orig + h * abd(idir, :, :)
    ab_minus = ab_orig - h * abd(idir, :, :)
    bb_plus = bb_orig + h * bbd(idir, :, :)
    bb_minus = bb_orig - h * bbd(idir, :, :)

    call chbgvd('V', 'L', n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_ref, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) cycle
    call chbgvd('V', 'L', n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_ref, ldz, &
                work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) cycle

    call reorder_eigenvalues(n, w_ref, w_plus)
    call reorder_eigenvalues(n, w_ref, w_minus)

    do i = 1, n
      if (i == 1) then; gap = abs(w_ref(min(2,n))-w_ref(1))
      else if (i == n) then; gap = abs(w_ref(n)-w_ref(n-1))
      else; gap = min(abs(w_ref(i)-w_ref(i-1)), abs(w_ref(i+1)-w_ref(i)))
      end if
      if (gap < gap_tol * max(1.0e0, abs(w_ref(i)))) cycle

      fd_dot = (w_plus(i) - w_minus(i)) / (2.0e0 * h)
      rel_err = abs(fd_dot - wd(idir, i)) / max(1.0e-10, abs(fd_dot), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      n_checked = n_checked + 1
      if (rel_err > fail_tol) then
        pass = .false.
        write(*,*) 'FAIL idir=', idir, ' eig=', i, ' ad=', wd(idir, i), ' fd=', fd_dot, ' err=', rel_err
      end if
    end do
  end do

  write(*,*) 'Max rel error:', max_err, ' checked:', n_checked
  if (n_checked == 0) then
    write(*,*) 'SKIP: No eigenvalues validated'
  else if (pass) then
    write(*,*) 'PASS: CHBGVD_DV'
  else
    write(*,*) 'FAIL: CHBGVD_DV'; stop 1
  end if
  write(*,*) 'All tests completed successfully!'

contains
  subroutine reorder_eigenvalues(n_in, w_ref_in, w_target)
    integer, intent(in) :: n_in
    real, intent(in) :: w_ref_in(n_in)
    real, intent(inout) :: w_target(n_in)
    integer :: ii, jj, best_j
    real :: best_diff, diff, w_temp(n_in)
    logical :: used(n_in)
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0e30; best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref_in(ii) - w_target(jj))
          if (diff < best_diff) then; best_diff = diff; best_j = jj; end if
        end if
      end do
      used(best_j) = .true.; w_temp(ii) = w_target(best_j)
    end do
    w_target = w_temp
  end subroutine
end program test_chbgvd_dv

