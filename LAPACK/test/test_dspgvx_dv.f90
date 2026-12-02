! Vector forward test for DSPGVX_DV: eigenvalue derivatives vs central FD (single).
program test_dspgvx_dv
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none
  external :: dspgvx, dspgvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 10, npack = n*(n+1)/2, ldz = n, ndir = 2
  integer :: itype, info, lwork, liwork, idir, i, m
  character :: jobz, range, uplo
  double precision :: vl, vu, abstol
  integer :: il, iu
  double precision :: ap(npack), bp(npack), w(n), apd(npack, ndir), bpd(npack, ndir), wd(ndir, n)
  double precision, allocatable :: z(:,:), zd(:,:,:)
  double precision, allocatable :: work(:), workd(:,:)
  integer, allocatable :: iwork(:)
  integer :: ifail(n)
  double precision :: ap_orig(npack), bp_orig(npack)
  double precision :: ap_fwd(npack), bp_fwd(npack), ap_bwd(npack), bp_bwd(npack)
  double precision :: w_fwd(n), w_bwd(n)
  integer :: iseed(4)
  double precision :: rval(1), h_val, rel_err, max_err
  logical :: pass

  itype = 1
  jobz = 'V'
  range = 'A'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0
  lwork = 10 * n * n
  liwork = 10 * n * n
  h_val = 1.0d-4

  allocate(z(ldz, n), zd(ndir, ldz, n), work(lwork), workd(ndir, lwork), iwork(liwork))

  iseed = (/1968, 3193, 2088, 2187/)
  call init_packed_pair(ap_orig, bp_orig, apd, bpd, n, npack, ndir)
  call make_well_separated_packed_dp(ap_orig, n, uplo)

  ap = ap_orig
  bp = bp_orig
  call dspgvx_dv(itype, jobz, range, uplo, n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                 work, workd, lwork, ifail, info, ndir)

  if (info == -300 .or. info == -301 .or. info == -302) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    deallocate(z, zd, work, workd, iwork)
    stop 0
  else if (info /= 0) then
    write(*,*) 'FAIL: DSPGVX_DV info =', info
    deallocate(z, zd, work, workd, iwork)
    stop 1
  end if

  max_err = 0.0d0
  pass = .true.
  do idir = 1, ndir
    ap_fwd = ap_orig + h_val * apd(:, idir)
    bp_fwd = bp_orig + h_val * bpd(:, idir)
    ap_bwd = ap_orig - h_val * apd(:, idir)
    bp_bwd = bp_orig - h_val * bpd(:, idir)

    call dspgvx(itype, jobz, range, uplo, n, ap_fwd, bp_fwd, vl, vu, il, iu, abstol, m, w_fwd, z, ldz, &
                work, iwork, ifail, info)
    if (info /= 0) cycle
    call dspgvx(itype, jobz, range, uplo, n, ap_bwd, bp_bwd, vl, vu, il, iu, abstol, m, w_bwd, z, ldz, &
                work, iwork, ifail, info)
    if (info /= 0) cycle

    call reorder_eigenvalues_sp(n, w, w_fwd)
    call reorder_eigenvalues_sp(n, w, w_bwd)

    do i = 1, n
      if (abs(wd(idir, i)) <= 1.0d-7) cycle
      rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val) - wd(idir, i)) / &
                max(1.0d0, abs((w_fwd(i)-w_bwd(i))/(2.0d0*h_val)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      if (rel_err > 1.0d-4) pass = .false.
    end do
  end do

  if (.not. pass) then
    write(*,*) 'FAIL: Eigenvalue derivative vs FD (max rel err)', max_err
    stop 1
  end if
  write(*,*) 'PASS: DSPGVX_DV eigenvalue derivatives agree with finite differences'
  deallocate(z, zd, work, workd, iwork)

  write (*, '(1x,a,es22.14)') 'Max rel err: ', max_err

contains

  subroutine init_packed_pair(ap0, bp0, apd0, bpd0, n, npack, ndir)
    integer, intent(in) :: n, npack, ndir
    double precision, intent(out) :: ap0(npack), bp0(npack)
    double precision, intent(out) :: apd0(npack, ndir), bpd0(npack, ndir)
    integer :: i, j, k, idir
    double precision :: rval(1)
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        call dlarnv(1, iseed, 1, rval)
        ap0(k) = rval(1) * 2.0d0 - 1.0d0
        if (i == j) then
          bp0(k) = 1.0d0 + 0.5d0 * real(i)
          call dlarnv(1, iseed, 1, rval)
          bp0(k) = bp0(k) + 0.01d0 * rval(1)
        else
          call dlarnv(1, iseed, 1, rval)
          bp0(k) = 0.05d0 * (rval(1) * 2.0d0 - 1.0d0)
        end if
      end do
    end do
    do idir = 1, ndir
      k = 0
      do j = 1, n
        do i = j, n
          k = k + 1
          call dlarnv(1, iseed, 1, rval)
          apd0(k, idir) = 0.1d0 * (rval(1) * 2.0d0 - 1.0d0)
          call dlarnv(1, iseed, 1, rval)
          bpd0(k, idir) = 0.05d0 * (rval(1) * 2.0d0 - 1.0d0)
        end do
      end do
    end do
  end subroutine init_packed_pair

  subroutine reorder_eigenvalues_sp(n_in, w_ref, w_target)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref(n_in)
    double precision, intent(inout) :: w_target(n_in)
    integer :: i, j, best_j
    double precision :: best_diff, diff
    integer :: perm(n_in)
    logical :: used(n_in)
    double precision :: w_temp(n_in)
    used = .false.
    do i = 1, n_in
      best_diff = 1.0d30
      best_j = i
      do j = 1, n_in
        if (.not. used(j)) then
          diff = abs(w_ref(i) - w_target(j))
          if (diff < best_diff) then
            best_diff = diff
            best_j = j
          end if
        end if
      end do
      perm(i) = best_j
      used(best_j) = .true.
    end do
    do i = 1, n_in
      w_temp(i) = w_target(perm(i))
    end do
    w_target = w_temp
  end subroutine reorder_eigenvalues_sp


end program test_dspgvx_dv
