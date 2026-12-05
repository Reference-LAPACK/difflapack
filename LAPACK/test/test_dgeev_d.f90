! Test program for DGEEV using DGEEV_D for derivatives
! Tests general real nonsymmetric eigenvalue decomposition
! Checks eigenvalue AND eigenvector derivatives (real + complex conjugate pairs)

program test_dgeev_d
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n
  integer, parameter :: ldvl = n
  integer, parameter :: ldvr = n

  integer :: info, info_fd, lwork

  double precision :: a(lda, n), wr(n), wi(n)
  double precision :: vl(ldvl, n), vr(ldvr, n)
  double precision :: ad(lda, n), wrd(n), wid(n)
  double precision :: vld(ldvl, n), vrd(ldvr, n)
  double precision, allocatable :: work(:), workd(:), work_fd(:)

  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: wr_fwd(n), wi_fwd(n), vr_fwd(ldvr, n), vl_fwd(ldvl, n)
  double precision :: wr_bwd(n), wi_bwd(n), vr_bwd(ldvr, n), vl_bwd(ldvl, n)

  integer :: i, j, ii
  integer :: iseed(4)
  double precision :: rval(1)

  lwork = 4*n
  allocate(work(lwork), workd(lwork), work_fd(lwork))

  write(*,*) '========================================'
  write(*,*) 'Testing DGEEV with DGEEV_D'
  write(*,*) '========================================'
  write(*,*) 'Matrix size:', n

  ! === Test 1: Well-separated eigenvalues ===
  write(*,*) ''
  write(*,*) '--- Test 1: Well-separated eigenvalues ---'

  iseed = (/2398, 2019, 360, 2429/)

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  a = a_orig
  ad = ad_orig
  call dgeev_d('V', 'V', n, a, ad, lda, wr, wrd, wi, wid, &
               vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)

  if (info == -100) then
    write(*,*) 'SKIP: Near-defective matrix (INFO=-100)'
    goto 200
  else if (info == -101) then
    write(*,*) 'SKIP: Repeated eigenvalues (INFO=-101)'
    goto 200
  else if (info /= 0) then
    write(*,*) 'ERROR: DGEEV_D returned info =', info
    stop 1
  end if

  call check_derivatives(1)

  ! === Test 2: Matrix with complex conjugate pair eigenvalues ===
  ! Eigenvalues: 3±2i, 1, 6, 8±1.5i (two complex pairs + two real)
200 continue
  write(*,*) ''
  write(*,*) '--- Test 2: Complex conjugate eigenvalues ---'

  call build_complex_eig_matrix(a_orig, lda, n)

  iseed = (/1111, 2222, 3333, 4441/)
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  a = a_orig
  ad = ad_orig
  call dgeev_d('V', 'V', n, a, ad, lda, wr, wrd, wi, wid, &
               vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)

  if (info == -100) then
    write(*,*) 'SKIP: Near-defective matrix (INFO=-100)'
    goto 300
  else if (info == -101) then
    write(*,*) 'SKIP: Repeated eigenvalues (INFO=-101)'
    goto 300
  else if (info /= 0) then
    write(*,*) 'ERROR: DGEEV_D returned info =', info
    stop 1
  end if

  call check_derivatives(2)

300 continue
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'

contains

  subroutine check_derivatives(test_num)
    implicit none
    integer, intent(in) :: test_num
    double precision, parameter :: h = 1.0d-6
    double precision :: max_err_wr, max_err_wi, max_err_vr, max_err_vl
    double precision :: relative_error, central_diff
    double precision :: vr_fd(n, n), vl_fd(n, n)
    double precision :: nrm
    integer :: col

    max_err_wr = 0.0d0
    max_err_wi = 0.0d0
    max_err_vr = 0.0d0
    max_err_vl = 0.0d0

    ! Forward perturbation
    a = a_orig + h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_fwd, wi_fwd, &
               vl_fwd, ldvl, vr_fwd, ldvr, work_fd, lwork, info_fd)

    ! Backward perturbation
    a = a_orig - h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_bwd, wi_bwd, &
               vl_bwd, ldvl, vr_bwd, ldvr, work_fd, lwork, info_fd)

    ! Align eigenvectors with full phase rotation
    call align_all_eigenvectors(n, wi, vr, vr_fwd)
    call align_all_eigenvectors(n, wi, vr, vr_bwd)
    call align_all_eigenvectors(n, wi, vl, vl_fwd)
    call align_all_eigenvectors(n, wi, vl, vl_bwd)

    ! Check eigenvalue derivatives
    do ii = 1, n
      central_diff = (wr_fwd(ii) - wr_bwd(ii)) / (2.0d0 * h)
      if (abs(wrd(ii)) > 1.0d-6) then
        relative_error = abs(central_diff - wrd(ii)) / abs(wrd(ii))
        max_err_wr = max(max_err_wr, relative_error)
      end if
      central_diff = (wi_fwd(ii) - wi_bwd(ii)) / (2.0d0 * h)
      if (abs(wid(ii)) > 1.0d-6) then
        relative_error = abs(central_diff - wid(ii)) / abs(wid(ii))
        max_err_wi = max(max_err_wi, relative_error)
      end if
    end do

    ! FD eigenvector derivatives
    do col = 1, n
      do i = 1, n
        vr_fd(i, col) = (vr_fwd(i, col) - vr_bwd(i, col)) / (2.0d0 * h)
        vl_fd(i, col) = (vl_fwd(i, col) - vl_bwd(i, col)) / (2.0d0 * h)
      end do
    end do

    ! Check right eigenvector derivatives (column-wise relative error)
    ii = 1
    do while (ii <= n)
      if (abs(wi(ii)) > 1.0d-8) then
        nrm = 0.0d0
        do i = 1, n
          nrm = nrm + vrd(i,ii)**2 + vrd(i,ii+1)**2
        end do
        nrm = sqrt(nrm)
        if (nrm > 1.0d-6) then
          relative_error = 0.0d0
          do i = 1, n
            relative_error = relative_error + (vrd(i,ii) - vr_fd(i,ii))**2 &
                           + (vrd(i,ii+1) - vr_fd(i,ii+1))**2
          end do
          relative_error = sqrt(relative_error) / nrm
          max_err_vr = max(max_err_vr, relative_error)
        end if
        ii = ii + 2
      else
        nrm = 0.0d0
        do i = 1, n
          nrm = nrm + vrd(i,ii)**2
        end do
        nrm = sqrt(nrm)
        if (nrm > 1.0d-6) then
          relative_error = 0.0d0
          do i = 1, n
            relative_error = relative_error + (vrd(i,ii) - vr_fd(i,ii))**2
          end do
          relative_error = sqrt(relative_error) / nrm
          max_err_vr = max(max_err_vr, relative_error)
        end if
        ii = ii + 1
      end if
    end do

    ! Check left eigenvector derivatives (column-wise relative error)
    ii = 1
    do while (ii <= n)
      if (abs(wi(ii)) > 1.0d-8) then
        nrm = 0.0d0
        do i = 1, n
          nrm = nrm + vld(i,ii)**2 + vld(i,ii+1)**2
        end do
        nrm = sqrt(nrm)
        if (nrm > 1.0d-6) then
          relative_error = 0.0d0
          do i = 1, n
            relative_error = relative_error + (vld(i,ii) - vl_fd(i,ii))**2 &
                           + (vld(i,ii+1) - vl_fd(i,ii+1))**2
          end do
          relative_error = sqrt(relative_error) / nrm
          max_err_vl = max(max_err_vl, relative_error)
        end if
        ii = ii + 2
      else
        nrm = 0.0d0
        do i = 1, n
          nrm = nrm + vld(i,ii)**2
        end do
        nrm = sqrt(nrm)
        if (nrm > 1.0d-6) then
          relative_error = 0.0d0
          do i = 1, n
            relative_error = relative_error + (vld(i,ii) - vl_fd(i,ii))**2
          end do
          relative_error = sqrt(relative_error) / nrm
          max_err_vl = max(max_err_vl, relative_error)
        end if
        ii = ii + 1
      end if
    end do

    write(*,'(A,I1,A,ES10.3)') ' Test ', test_num, ' WR rel error: ', max_err_wr
    write(*,'(A,I1,A,ES10.3)') ' Test ', test_num, ' WI rel error: ', max_err_wi
    write(*,'(A,I1,A,ES10.3)') ' Test ', test_num, ' VR rel error: ', max_err_vr
    write(*,'(A,I1,A,ES10.3)') ' Test ', test_num, ' VL rel error: ', max_err_vl

    if (max_err_wr > 1.0d-3) then
      write(*,*) 'FAIL: WR derivative error too large'
      stop 1
    end if
    if (max_err_wi > 1.0d-3) then
      write(*,*) 'FAIL: WI derivative error too large'
      stop 1
    end if
    if (max_err_vr > 1.0d-2) then
      write(*,*) 'FAIL: VR derivative error too large'
      stop 1
    end if
    if (max_err_vl > 1.0d-2) then
      write(*,*) 'FAIL: VL derivative error too large'
      stop 1
    end if
    write(*,'(A,I1,A)') ' Test ', test_num, ' PASS'
  end subroutine

  subroutine align_all_eigenvectors(nn, ww_i, v_ref, v_target)
    implicit none
    integer, intent(in) :: nn
    double precision, intent(in) :: ww_i(nn), v_ref(nn, nn)
    double precision, intent(inout) :: v_target(nn, nn)
    integer :: col
    double precision :: dot_val
    double precision :: dot_rr, dot_ri, dot_ir, dot_ii
    double precision :: cos_theta, sin_theta, mag
    double precision :: tr, ti

    col = 1
    do while (col <= nn)
      if (abs(ww_i(col)) > 1.0d-8) then
        ! Complex conjugate pair: use full phase rotation
        ! v_ref = VR(:,col) + i*VR(:,col+1)
        ! v_target = VT(:,col) + i*VT(:,col+1)
        ! Compute v_ref^H * v_target
        dot_rr = 0.0d0
        dot_ri = 0.0d0
        dot_ir = 0.0d0
        dot_ii = 0.0d0
        do i = 1, nn
          dot_rr = dot_rr + v_ref(i,col)*v_target(i,col)
          dot_ri = dot_ri + v_ref(i,col)*v_target(i,col+1)
          dot_ir = dot_ir + v_ref(i,col+1)*v_target(i,col)
          dot_ii = dot_ii + v_ref(i,col+1)*v_target(i,col+1)
        end do
        cos_theta = dot_rr + dot_ii
        sin_theta = dot_ri - dot_ir
        mag = sqrt(cos_theta**2 + sin_theta**2)
        if (mag > 1.0d-10) then
          cos_theta = cos_theta / mag
          sin_theta = sin_theta / mag
          ! Rotate v_target by conj(phase/|phase|)
          do i = 1, nn
            tr = v_target(i, col)
            ti = v_target(i, col+1)
            v_target(i, col)   = cos_theta*tr + sin_theta*ti
            v_target(i, col+1) = -sin_theta*tr + cos_theta*ti
          end do
        end if
        col = col + 2
      else
        ! Real: sign alignment
        dot_val = 0.0d0
        do i = 1, nn
          dot_val = dot_val + v_ref(i,col)*v_target(i,col)
        end do
        if (dot_val < 0.0d0) then
          do i = 1, nn
            v_target(i, col) = -v_target(i, col)
          end do
        end if
        col = col + 1
      end if
    end do
  end subroutine

  subroutine build_complex_eig_matrix(amat, ld, nn)
    implicit none
    integer, intent(in) :: ld, nn
    double precision, intent(out) :: amat(ld, nn)
    double precision :: T(nn, nn), Q(nn, nn), tmp(nn, nn), tau(nn)
    double precision :: qwork(4*nn)
    integer :: qinfo, seed(4), k
    double precision :: rv(1)

    T = 0.0d0
    ! Block 1: eigenvalues 3 ± 2i
    T(1,1) = 3.0d0;  T(1,2) = -2.0d0
    T(2,1) = 2.0d0;  T(2,2) = 3.0d0
    ! Real eigenvalue 1
    T(3,3) = 1.0d0
    ! Real eigenvalue 6
    T(4,4) = 6.0d0
    ! Block 2: eigenvalues 8 ± 1.5i
    T(5,5) = 8.0d0;  T(5,6) = -1.5d0
    T(6,5) = 1.5d0;  T(6,6) = 8.0d0

    ! Build random orthogonal Q via QR of random matrix
    seed = (/4321, 8765, 2109, 6543/)
    do j = 1, nn
      do i = 1, nn
        call dlarnv(1, seed, 1, rv)
        Q(i, j) = rv(1)
      end do
    end do
    call dgeqrf(nn, nn, Q, nn, tau, qwork, 4*nn, qinfo)
    call dorgqr(nn, nn, nn, Q, nn, tau, qwork, 4*nn, qinfo)

    ! A = Q * T * Q^T
    call dgemm('N', 'N', nn, nn, nn, 1.0d0, Q, nn, T, nn, 0.0d0, tmp, nn)
    call dgemm('N', 'T', nn, nn, nn, 1.0d0, tmp, nn, Q, nn, 0.0d0, amat, ld)
  end subroutine

end program test_dgeev_d
