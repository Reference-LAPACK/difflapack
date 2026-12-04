! Test program for DSYGVD using DSYGVD_D
! Tests eigenvalue AND eigenvector derivatives for generalized
! symmetric eigenvalue problem A*x = lambda*B*x
program test_dsygvd_d
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none

  integer, parameter :: n = 4
  integer, parameter :: lda = n, ldb = n
  integer :: info, info_fd, lwork, liwork
  integer :: itype = 1  ! A*x = λ*B*x

  DOUBLE PRECISION :: a(lda, n), b(ldb, n), w(n)
  DOUBLE PRECISION :: ad(lda, n), bd(ldb, n), wd(n)
  DOUBLE PRECISION, allocatable :: work(:), workd(:), work_fd(:)
  INTEGER, allocatable :: iwork(:), iwork_fd(:)

  DOUBLE PRECISION :: a_orig(lda, n), b_orig(ldb, n)
  DOUBLE PRECISION :: ad_orig(lda, n), bd_orig(ldb, n)
  DOUBLE PRECISION :: a_fwd(lda, n), b_fwd(ldb, n)
  DOUBLE PRECISION :: a_bwd(lda, n), b_bwd(ldb, n)
  DOUBLE PRECISION :: w_fwd(n), w_bwd(n)
  DOUBLE PRECISION :: z_fwd(lda, n), z_bwd(lda, n)

  integer :: i, j, k, iseed(4)
  DOUBLE PRECISION :: rval(1), max_err_w, max_err_z, relative_error
  DOUBLE PRECISION :: h_val, fd_val, dot_val, nrm, nrm_fd
  logical :: pass
  character(len=1) :: uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx, perm(n)

  lwork = 10 * (1 + 6*n + 2*n**2)
  liwork = 10 * max(3 + 5*n, 1)
  allocate(work(lwork), workd(lwork), work_fd(lwork))
  allocate(iwork(liwork), iwork_fd(liwork))

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,'(A,A,A)') '  Testing DSYGVD_D (UPLO=', uplo, ')'
    write(*,*) '========================================'

    iseed = (/2405, 1774, 3917, 463/)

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

    call make_well_separated_sym_dp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    ad = ad_orig
    bd = bd_orig

    call dsygvd_d(itype, 'V', uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                 work, workd, lwork, iwork, liwork, info)

    if (info == -300 .or. info == -301 .or. info == -302) then
      write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
      cycle
    else if (info /= 0) then
      write(*,*) 'ERROR: DSYGVD_D returned info =', info
      stop 1
    end if

    ! Eigenvectors are in A on exit, eigenvector derivatives in AD
    h_val = 1.0d-8
    max_err_w = 0.0d0
    max_err_z = 0.0d0
    pass = .true.

    ! Forward perturbation
    a_fwd = a_orig + h_val * ad_orig
    b_fwd = b_orig + h_val * bd_orig
    do j = 1, n
      do i = j+1, n
        a_fwd(i,j) = a_fwd(j,i)
        b_fwd(i,j) = b_fwd(j,i)
      end do
    end do
    do i = 1, n
      if (b_fwd(i,i) < 0.1d0) b_fwd(i,i) = 0.1d0
    end do
    z_fwd = a_fwd
    call dsygvd(itype, 'V', uplo, n, z_fwd, lda, b_fwd, ldb, w_fwd, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: Forward DSYGVD failed'
      cycle
    end if

    ! Backward perturbation
    a_bwd = a_orig - h_val * ad_orig
    b_bwd = b_orig - h_val * bd_orig
    do j = 1, n
      do i = j+1, n
        a_bwd(i,j) = a_bwd(j,i)
        b_bwd(i,j) = b_bwd(j,i)
      end do
    end do
    do i = 1, n
      if (b_bwd(i,i) < 0.1d0) b_bwd(i,i) = 0.1d0
    end do
    z_bwd = a_bwd
    call dsygvd(itype, 'V', uplo, n, z_bwd, lda, b_bwd, ldb, w_bwd, work_fd, lwork, iwork_fd, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'SKIP: Backward DSYGVD failed'
      cycle
    end if

    ! Reorder perturbed eigenvalues to match base
    call match_eigenvalues(n, w, w_fwd, perm)
    call apply_perm_w(n, perm, w_fwd)
    call apply_perm_z(n, perm, z_fwd, lda)
    call match_eigenvalues(n, w, w_bwd, perm)
    call apply_perm_w(n, perm, w_bwd)
    call apply_perm_z(n, perm, z_bwd, lda)

    ! Sign-align perturbed eigenvectors
    do i = 1, n
      dot_val = 0.0d0
      do k = 1, n
        dot_val = dot_val + a(k,i)*z_fwd(k,i)
      end do
      if (dot_val < 0.0d0) z_fwd(:,i) = -z_fwd(:,i)
      dot_val = 0.0d0
      do k = 1, n
        dot_val = dot_val + a(k,i)*z_bwd(k,i)
      end do
      if (dot_val < 0.0d0) z_bwd(:,i) = -z_bwd(:,i)
    end do

    ! Check eigenvalue derivatives
    do i = 1, n
      fd_val = (w_fwd(i) - w_bwd(i)) / (2.0d0 * h_val)
      if (abs(wd(i)) > 1.0d-6) then
        relative_error = abs(fd_val - wd(i)) / abs(wd(i))
        max_err_w = max(max_err_w, relative_error)
        if (relative_error > 1.0d-3) pass = .false.
      end if
    end do

    ! Check eigenvector derivatives (column-wise)
    do i = 1, n
      nrm = 0.0d0
      nrm_fd = 0.0d0
      do k = 1, n
        nrm = nrm + ad(k,i)**2
        fd_val = (z_fwd(k,i) - z_bwd(k,i)) / (2.0d0 * h_val)
        nrm_fd = nrm_fd + fd_val**2
      end do
      nrm = max(sqrt(nrm), sqrt(nrm_fd))
      if (nrm > 1.0d-6) then
        relative_error = 0.0d0
        do k = 1, n
          fd_val = (z_fwd(k,i) - z_bwd(k,i)) / (2.0d0 * h_val)
          relative_error = relative_error + (ad(k,i) - fd_val)**2
        end do
        relative_error = sqrt(relative_error) / nrm
        max_err_z = max(max_err_z, relative_error)
        if (relative_error > 1.0d-2) pass = .false.
      end if
    end do

    write(*,*) 'Max rel error (W):', max_err_w
    write(*,*) 'Max rel error (Z):', max_err_z

    if (pass) then
      write(*,*) 'PASS: Derivatives are accurate'
    else
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if

    write(*,*) ''
  end do  ! uplo loop

  write(*,*) 'All tests completed successfully!'

contains

  subroutine match_eigenvalues(nn, w_ref, w_tgt, perm)
    implicit none
    integer, intent(in) :: nn
    double precision, intent(in) :: w_ref(nn), w_tgt(nn)
    integer, intent(out) :: perm(nn)
    integer :: i, j, best_j
    double precision :: dist, best_dist
    logical :: used(nn)
    used = .false.
    do i = 1, nn
      best_dist = huge(1.0d0)
      best_j = i
      do j = 1, nn
        if (.not. used(j)) then
          dist = abs(w_ref(i) - w_tgt(j))
          if (dist < best_dist) then
            best_dist = dist
            best_j = j
          end if
        end if
      end do
      perm(i) = best_j
      used(best_j) = .true.
    end do
  end subroutine

  subroutine apply_perm_w(nn, perm, ww)
    implicit none
    integer, intent(in) :: nn, perm(nn)
    double precision, intent(inout) :: ww(nn)
    double precision :: tmp(nn)
    integer :: i
    do i = 1, nn
      tmp(i) = ww(perm(i))
    end do
    ww = tmp
  end subroutine

  subroutine apply_perm_z(nn, perm, zz, ldz)
    implicit none
    integer, intent(in) :: nn, ldz, perm(nn)
    double precision, intent(inout) :: zz(ldz, nn)
    double precision :: tmp(nn, nn)
    integer :: i
    do i = 1, nn
      tmp(:,i) = zz(:,perm(i))
    end do
    zz(1:nn, 1:nn) = tmp
  end subroutine

end program test_dsygvd_d
