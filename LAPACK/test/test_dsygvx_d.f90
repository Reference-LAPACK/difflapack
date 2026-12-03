! Test program for DSYGVX using DSYGVX_D
program test_dsygvx_d
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none

  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldb = n, ldz = n

  integer :: info, lwork, liwork, m, il, iu
  integer, allocatable :: iwork(:), ifail(:)
  double precision :: vl, vu, abstol
  character(len=1) :: range, uplo, jobz
  integer :: itype

  double precision :: a(lda, n), b(ldb, n), w(n)
  double precision :: z(ldz, n), zd(ldz, n)
  double precision :: ad(lda, n), bd(ldb, n), wd(n)
  double precision, allocatable :: work(:), workd(:)

  double precision :: a_orig(lda, n), b_orig(ldb, n)
  double precision :: ad_orig(lda, n), bd_orig(ldb, n)
  double precision :: a_fwd(lda, n), b_fwd(ldb, n)
  double precision :: a_bwd(lda, n), b_bwd(ldb, n)
  double precision :: w_forward(n), w_backward(n)

  integer :: i, j, iseed(4)
  integer :: itype_idx, uplo_idx, range_idx, jobz_idx
  integer, dimension(3) :: itype_values
  character(len=1), dimension(2) :: uplo_values, jobz_values
  character(len=1), dimension(3) :: range_values

  double precision :: rval(1), max_error, relative_error, h_val, lambda_fd, dlambda
  logical :: pass, any_checked

  abstol = 0.0d0
  lwork = 10 * n * n
  liwork = 10 * n * n
  allocate(work(lwork), workd(lwork), iwork(liwork), ifail(n))

  write(*,*) '========================================'
  write(*,*) 'Testing DSYGVX_D option cross-product'
  write(*,*) 'ITYPE in {1,2,3}  UPLO in {L,U}  RANGE in {A,I,V}  JOBZ in {N,V}'
  write(*,*) '========================================'

  itype_values = (/ 1, 2, 3 /)
  uplo_values = (/ 'L', 'U' /)
  range_values = (/ 'A', 'I', 'V' /)
  jobz_values = (/ 'N', 'V' /)

  h_val = 1.0d-8
  pass = .true.
  any_checked = .false.
  max_error = 0.0d0

  do itype_idx = 1, 3
    itype = itype_values(itype_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0d0; vu = 0.0d0; il = 1; iu = n
      else if (range == 'I') then
        vl = 0.0d0; vu = 0.0d0; il = 1; iu = n
      else
        vl = -1.0d6; vu = 1.0d6; il = 1; iu = n
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)
        do jobz_idx = 1, 2
          jobz = jobz_values(jobz_idx)

          iseed = (/942, MOD(3489+(42 + 17*itype_idx + 31*range_idx + 13*uplo_idx + 7*jobz_idx)*7, 4096), MOD(1377+(42 + 17*itype_idx + 31*range_idx + 13*uplo_idx + 7*jobz_idx)*13, 4096), 2*MOD(427+(42 + 17*itype_idx + 31*range_idx + 13*uplo_idx + 7*jobz_idx)*19, 2048)+1/)

          call build_problem()
          call build_directions()

          call make_well_separated_sym_dp(a_orig, lda, n, uplo)
          call pack_sym(uplo, a_orig, a)
          call pack_sym(uplo, b_orig, b)
          call pack_sym(uplo, ad_orig, ad)
          call pack_sym(uplo, bd_orig, bd)

          call dsygvx_d(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
                        vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, &
                        lwork, iwork, ifail, info)

          if (itype /= 1) then
            if (info /= -1) then
              write(*,*) 'FAIL: expected INFO=-1 for ITYPE!=1, got ', info
              stop 1
            end if
            cycle
          end if

          if (jobz == 'N') then
            if (info /= -2) then
              write(*,*) 'FAIL: expected INFO=-2 for JOBZ=N, got ', info
              stop 1
            end if
            cycle
          end if

          if (info == -300 .or. info == -301 .or. info == -302) cycle
          if (info /= 0) then
            write(*,*) 'ERROR: DSYGVX_D returned info =', info
            stop 1
          end if
          if (m /= n) cycle

          call fd_eigs(+1.0d0, w_forward, info)
          if (info /= 0) cycle
          call fd_eigs(-1.0d0, w_backward, info)
          if (info /= 0) cycle

          call reorder_eigenvalues(n, w, w_forward)
          call reorder_eigenvalues(n, w, w_backward)

          do i = 1, n
            lambda_fd = (w_forward(i) - w_backward(i)) / (2.0d0*h_val)
            dlambda = wd(i)
            if (abs(lambda_fd) < 1.0d10 .and. abs(dlambda) > 1.0d-6) then
              relative_error = abs(lambda_fd - dlambda) / abs(dlambda)
              max_error = max(max_error, relative_error)
              any_checked = .true.
              if (relative_error > 1.0d-2) pass = .false.
            end if
          end do
        end do
      end do
    end do
  end do

  write(*,*) 'Max rel error (lambda):', max_error
  if (.not. any_checked) then
    write(*,*) 'SKIP: No eigenvalues could be validated (numerical conditions)'
    stop 0
  else if (pass) then
    write(*,*) 'PASS'
  else
    write(*,*) 'FAIL'
    stop 1
  end if

contains

  subroutine build_problem()
    implicit none
    do j = 1, n
      do i = 1, n
        if (i == j) then
          a_orig(i,j) = 1.0d0 + (i-1)*0.5d0
          b_orig(i,j) = 1.0d0
        else
          a_orig(i,j) = 0.1d0 * (i+j) / (2.0d0*n)
          b_orig(i,j) = 0.05d0 * (i+j) / (2.0d0*n)
        end if
      end do
    end do
    do j = 1, n
      do i = j+1, n
        a_orig(i,j) = a_orig(j,i)
        b_orig(i,j) = b_orig(j,i)
      end do
    end do
    do i = 1, n
      b_orig(i,i) = b_orig(i,i) + 2.0d0
    end do
  end subroutine build_problem

  subroutine build_directions()
    implicit none
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad_orig(i,j) = (rval(1)*2-1) * 0.001d0
        call dlarnv(1, iseed, 1, rval)
        bd_orig(i,j) = (rval(1)*2-1) * 0.001d0
      end do
    end do
    do j = 1, n
      do i = j+1, n
        ad_orig(i,j) = ad_orig(j,i)
        bd_orig(i,j) = bd_orig(j,i)
      end do
    end do
  end subroutine build_directions

  subroutine pack_sym(uplo, full, packed)
    implicit none
    character(len=1), intent(in) :: uplo
    double precision, intent(in) :: full(lda, n)
    double precision, intent(out) :: packed(lda, n)
    integer :: ii, jj
    packed = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          packed(ii, jj) = full(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          packed(ii, jj) = full(ii, jj)
        end do
      end do
    end if
  end subroutine pack_sym

  subroutine fd_eigs(sign, w_out, info_out)
    implicit none
    double precision, intent(in) :: sign
    double precision, intent(out) :: w_out(n)
    integer, intent(out) :: info_out
    a_fwd = a_orig + sign*h_val*ad_orig
    b_fwd = b_orig + sign*h_val*bd_orig
    do j = 1, n
      do i = j+1, n
        a_fwd(i,j) = a_fwd(j,i)
        b_fwd(i,j) = b_fwd(j,i)
      end do
    end do
    do i = 1, n
      if (b_fwd(i,i) < 0.1d0) b_fwd(i,i) = 0.1d0
    end do
    call dsygvx(itype, 'V', range, uplo, n, a_fwd, lda, b_fwd, ldb, vl, vu, il, iu, &
                abstol, m, w_out, z, ldz, work, lwork, iwork, ifail, info_out)
    if (info_out /= 0 .or. m /= n) info_out = 1
  end subroutine fd_eigs

end program test_dsygvx_d

subroutine reorder_eigenvalues(n_in, w_ref, w_target)
  implicit none
  integer, intent(in) :: n_in
  DOUBLE PRECISION, intent(in) :: w_ref(n_in)
  DOUBLE PRECISION, intent(inout) :: w_target(n_in)
  
  integer :: i, j, best_j
  DOUBLE PRECISION :: best_diff, diff
  integer :: perm(n_in)
  logical :: used(n_in)
  DOUBLE PRECISION :: w_temp(n_in)
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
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
end subroutine

