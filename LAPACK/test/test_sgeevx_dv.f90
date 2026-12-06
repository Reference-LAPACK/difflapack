! Vector test for SGEEVX_DV with full derivative validation.
! Checks eigenvalue derivatives (WR, WI) and eigenvector derivatives (VR)
! for all eigenvalue types (real + complex conjugate pairs).
program test_sgeevx_dv
  use test_precheck_common, only: make_well_separated_general_sp
  implicit none
  external :: sgeevx, sgeevx_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 6, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, info_fd, lwork, ilo, ihi
  integer :: iwork(2*n)
  real :: a(lda, n), wr(n), wi(n), vl(ldvl, n), vr(ldvr, n)
  real :: ad(ndir, lda, n), wrd(ndir, n), wid(ndir, n)
  real :: vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  real :: scale_arr(n), rconde(n), rcondv(n), abnrm
  real, allocatable :: work(:), workd(:,:)
  real :: a_orig(lda, n), a_tmp(lda, n)
  real :: wr_fwd(n), wi_fwd(n), wr_bwd(n), wi_bwd(n)
  real :: vl_fwd(ldvl, n), vr_fwd(ldvr, n)
  real :: vl_bwd(ldvl, n), vr_bwd(ldvr, n)
  integer :: i, j, k, ii, idir, iseed(4)
  integer :: perm_fwd(n), perm_bwd(n)
  real :: rval(1), h_val
  real :: max_err_wr, max_err_wi, max_err_vr
  real :: wrd_fd, wid_fd, rel_err, ref_val
  real :: dot_val, fd_val, fd_re, fd_im, ad_re, ad_im
  real :: vnorm_sq, proj_a, proj_f, cr1, ci1
  real :: col_err, col_ref, col_fd
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/3133, 1077, 2056, 3601/)
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      a_orig(i,j) = rval(1)*2.0e0 - 1.0e0
    end do
  end do
  call make_well_separated_general_sp(a_orig, lda, n)
  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ad(idir, i, j) = rval(1)*2.0e0 - 1.0e0
      end do
    end do
  end do

  a = a_orig
  write(*,'(1x,a)') 'Testing SGEEVX_DV (vector derivative validation)'

  call sgeevx_dv('N', 'V', 'V', 'N', n, a, ad, lda, wr, wrd, wi, wid, &
                 vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale_arr, abnrm, &
                 rconde, rcondv, work, workd, lwork, iwork, info, ndir)

  if (info /= 0) then
    write(*,*) 'FAIL: SGEEVX_DV returned info =', info
    deallocate(work, workd)
    stop 1
  end if

  h_val = 1.0e-3
  max_err_wr = 0.0e0
  max_err_wi = 0.0e0
  max_err_vr = 0.0e0
  pass = .true.

  do idir = 1, ndir
    ! Forward perturbation
    do j = 1, n
      do i = 1, n
        a_tmp(i,j) = a_orig(i,j) + h_val * ad(idir, i, j)
      end do
    end do
    call sgeevx('N', 'V', 'V', 'N', n, a_tmp, lda, wr_fwd, wi_fwd, &
                vl_fwd, ldvl, vr_fwd, ldvr, ilo, ihi, scale_arr, abnrm, &
                rconde, rcondv, work, lwork, iwork, info_fd)
    if (info_fd /= 0) cycle

    ! Backward perturbation
    do j = 1, n
      do i = 1, n
        a_tmp(i,j) = a_orig(i,j) - h_val * ad(idir, i, j)
      end do
    end do
    call sgeevx('N', 'V', 'V', 'N', n, a_tmp, lda, wr_bwd, wi_bwd, &
                vl_bwd, ldvl, vr_bwd, ldvr, ilo, ihi, scale_arr, abnrm, &
                rconde, rcondv, work, lwork, iwork, info_fd)
    if (info_fd /= 0) cycle

    call match_eigs_sp(n, wr, wi, wr_fwd, wi_fwd, perm_fwd)
    call match_eigs_sp(n, wr, wi, wr_bwd, wi_bwd, perm_bwd)

    ! --- Eigenvalue derivative checks ---
    do i = 1, n
      wrd_fd = (wr_fwd(perm_fwd(i)) - wr_bwd(perm_bwd(i))) / (2.0e0 * h_val)
      ref_val = max(abs(wrd(idir, i)), abs(wrd_fd), 1.0e-6)
      if (ref_val < 1.0e-4) cycle
      rel_err = abs(wrd_fd - wrd(idir, i)) / ref_val
      max_err_wr = max(max_err_wr, rel_err)
      if (rel_err > 5.0e-2) then
        write(*,*) 'FAIL: WR deriv idir=', idir, ' i=', i, ' err=', rel_err
        pass = .false.
      end if

      if (abs(wi(i)) > 1.0e-4) then
        wid_fd = (wi_fwd(perm_fwd(i)) - wi_bwd(perm_bwd(i))) / (2.0e0 * h_val)
        ref_val = max(abs(wid(idir, i)), abs(wid_fd), 1.0e-6)
        if (ref_val >= 1.0e-4) then
          rel_err = abs(wid_fd - wid(idir, i)) / ref_val
          max_err_wi = max(max_err_wi, rel_err)
          if (rel_err > 5.0e-2) then
            write(*,*) 'FAIL: WI deriv idir=', idir, ' i=', i, ' err=', rel_err
            pass = .false.
          end if
        end if
      end if
    end do

    ! --- Eigenvector derivative checks ---
    ii = 1
    do while (ii <= n)
      if (abs(wi(ii)) < 1.0e-4) then
        ! Real eigenvalue
        k = perm_fwd(ii)
        dot_val = 0.0e0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j, k) * vr(j, ii)
        end do
        if (dot_val < 0.0e0) then
          do j = 1, n
            vr_fwd(j, k) = -vr_fwd(j, k)
          end do
        end if

        k = perm_bwd(ii)
        dot_val = 0.0e0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j, k) * vr(j, ii)
        end do
        if (dot_val < 0.0e0) then
          do j = 1, n
            vr_bwd(j, k) = -vr_bwd(j, k)
          end do
        end if

        ! Project out v_i from both analytical and FD
        vnorm_sq = 0.0e0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j, ii)**2
        end do

        proj_a = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j, ii) * vrd(idir, j, ii)
        end do
        proj_a = proj_a / vnorm_sq

        proj_f = 0.0e0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) / (2.0e0 * h_val)
          proj_f = proj_f + vr(j, ii) * fd_val
        end do
        proj_f = proj_f / vnorm_sq

        col_err = 0.0e0
        col_ref = 0.0e0
        col_fd = 0.0e0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) / (2.0e0 * h_val)
          ad_re = vrd(idir, j, ii) - proj_a * vr(j, ii)
          fd_re = fd_val - proj_f * vr(j, ii)
          col_err = col_err + (fd_re - ad_re)**2
          col_ref = col_ref + ad_re**2
          col_fd = col_fd + fd_re**2
        end do
        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0e-6)
        rel_err = sqrt(col_err) / col_ref
        max_err_vr = max(max_err_vr, rel_err)
        if (rel_err > 1.0e-1) then
          write(*,*) 'FAIL: VR real idir=', idir, ' ii=', ii, ' err=', rel_err
          pass = .false.
        end if
        ii = ii + 1
      else
        ! Complex conjugate pair at (ii, ii+1)
        ! Phase-align perturbed eigenvectors using full complex rotation
        k = perm_fwd(ii)
        proj_a = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j,ii)*vr_fwd(j,k) &
                           + vr(j,ii+1)*vr_fwd(j,k+1)
          proj_f = proj_f + vr(j,ii)*vr_fwd(j,k+1) &
                           - vr(j,ii+1)*vr_fwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0e-10) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_fwd(j,k) + ci1*vr_fwd(j,k+1)
            fd_im = cr1*vr_fwd(j,k+1) - ci1*vr_fwd(j,k)
            vr_fwd(j,k) = fd_re
            vr_fwd(j,k+1) = fd_im
          end do
        end if

        k = perm_bwd(ii)
        proj_a = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j,ii)*vr_bwd(j,k) &
                           + vr(j,ii+1)*vr_bwd(j,k+1)
          proj_f = proj_f + vr(j,ii)*vr_bwd(j,k+1) &
                           - vr(j,ii+1)*vr_bwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0e-10) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_bwd(j,k) + ci1*vr_bwd(j,k+1)
            fd_im = cr1*vr_bwd(j,k+1) - ci1*vr_bwd(j,k)
            vr_bwd(j,k) = fd_re
            vr_bwd(j,k+1) = fd_im
          end do
        end if

        ! Complex gauge projection
        vnorm_sq = 0.0e0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j, ii)**2 + vr(j, ii+1)**2
        end do

        ! Analytical: conj(v)^T * dv
        proj_a = 0.0e0  ! real part
        proj_f = 0.0e0  ! imag part
        do j = 1, n
          proj_a = proj_a + vr(j, ii)*vrd(idir, j, ii) &
                          + vr(j, ii+1)*vrd(idir, j, ii+1)
          proj_f = proj_f + vr(j, ii)*vrd(idir, j, ii+1) &
                          - vr(j, ii+1)*vrd(idir, j, ii)
        end do

        ! FD: conj(v)^T * dv_fd
        dot_val = 0.0e0  ! real part
        fd_val = 0.0e0   ! imag part
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) / (2.0e0 * h_val)
          fd_im = (vr_fwd(j, perm_fwd(ii)+1) - vr_bwd(j, perm_bwd(ii)+1)) / (2.0e0 * h_val)
          dot_val = dot_val + vr(j, ii)*fd_re + vr(j, ii+1)*fd_im
          fd_val = fd_val + vr(j, ii)*fd_im - vr(j, ii+1)*fd_re
        end do

        col_err = 0.0e0
        col_ref = 0.0e0
        col_fd = 0.0e0
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) / (2.0e0 * h_val)
          fd_im = (vr_fwd(j, perm_fwd(ii)+1) - vr_bwd(j, perm_bwd(ii)+1)) / (2.0e0 * h_val)
          ! Projected analytical
          ad_re = vrd(idir, j, ii) &
            - (proj_a*vr(j, ii) - proj_f*vr(j, ii+1)) / vnorm_sq
          ad_im = vrd(idir, j, ii+1) &
            - (proj_a*vr(j, ii+1) + proj_f*vr(j, ii)) / vnorm_sq
          ! Projected FD
          cr1 = fd_re &
            - (dot_val*vr(j, ii) - fd_val*vr(j, ii+1)) / vnorm_sq
          ci1 = fd_im &
            - (dot_val*vr(j, ii+1) + fd_val*vr(j, ii)) / vnorm_sq
          col_err = col_err + (cr1 - ad_re)**2 + (ci1 - ad_im)**2
          col_ref = col_ref + ad_re**2 + ad_im**2
          col_fd = col_fd + cr1**2 + ci1**2
        end do

        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0e-6)
        rel_err = sqrt(col_err) / col_ref
        max_err_vr = max(max_err_vr, rel_err)
        if (rel_err > 1.0e-1) then
          write(*,*) 'FAIL: VR complex idir=', idir, ' ii=', ii, ' err=', rel_err
          pass = .false.
        end if
        ii = ii + 2
      end if
    end do
  end do

  write(*,*) 'Max rel error (WR):', max_err_wr
  write(*,*) 'Max rel error (WI):', max_err_wi
  write(*,*) 'Max rel error (VR):', max_err_vr
  if (.not. pass) then
    write(*,*) 'FAIL: See errors above'
    deallocate(work, workd)
    stop 1
  end if
  write(*,*) 'PASS: All derivatives accurate'
  deallocate(work, workd)
end program test_sgeevx_dv


subroutine match_eigs_sp(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm)
  implicit none
  integer, intent(in) :: n_in
  real, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  real, intent(in) :: wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(out) :: perm(n_in)

  integer :: i, j, best_j
  real :: dist, best_dist
  logical :: used(n_in)

  used = .false.
  do i = 1, n_in
    best_dist = huge(1.0e0)
    best_j = i
    do j = 1, n_in
      if (.not. used(j)) then
        dist = (wr_ref(i) - wr_tgt(j))**2 + (wi_ref(i) - wi_tgt(j))**2
        if (dist < best_dist) then
          best_dist = dist
          best_j = j
        end if
      end if
    end do
    perm(i) = best_j
    used(best_j) = .true.
  end do
end subroutine match_eigs_sp
