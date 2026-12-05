! Vector test for DGEEVX_DV: validates eigenvalue AND eigenvector derivatives
! for all eigenvalue types (real + complex conjugate pairs) across ndir directions.
program test_dgeevx_dv
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none
  external :: dgeevx, dgeevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 6, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, info_fd, lwork, ilo, ihi
  integer :: iwork(2*n)
  double precision :: a(lda, n), wr(n), wi(n), vl(ldvl, n), vr(ldvr, n)
  double precision :: ad(ndir, lda, n), wrd(ndir, n), wid(ndir, n)
  double precision :: vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  double precision :: scale_arr(n), rconde(n), rcondv(n), abnrm
  double precision, allocatable :: work(:), workd(:,:)
  double precision :: a_orig(lda, n), a_tmp(lda, n)
  double precision :: wr_fwd(n), wi_fwd(n), wr_bwd(n), wi_bwd(n)
  double precision :: vl_fwd(ldvl, n), vr_fwd(ldvr, n)
  double precision :: vl_bwd(ldvl, n), vr_bwd(ldvr, n)
  integer :: i, j, k, kk, idir, iseed(4)
  integer :: perm_fwd(n), perm_bwd(n)
  double precision :: rval(1), h_val
  double precision :: max_err_wr, max_err_wi, max_err_vr
  double precision :: wrd_fd, wid_fd, rel_err, ref_val
  double precision :: dot_val, fd_val, vnorm_sq
  double precision :: proj_a, proj_f, col_err, col_ref, col_fd
  double precision :: fd_re, fd_im, ad_re, ad_im, cr1, ci1
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/4050, 3369, 3772, 1485/)

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      a_orig(i,j) = rval(1)*2.0d0 - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad(idir, i, j) = (rval(1)*2.0d0 - 1.0d0) * 0.001d0
      end do
    end do
  end do

  a = a_orig
  write(*,'(1x,a)') 'Testing DGEEVX_DV (vector derivative validation)'

  call dgeevx_dv('N', 'V', 'V', 'N', n, a, ad, lda, wr, wrd, wi, wid, &
                 vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale_arr, abnrm, &
                 rconde, rcondv, work, workd, lwork, iwork, info, ndir)

  if (info /= 0) then
    write(*,*) 'FAIL: DGEEVX_DV returned info =', info
    deallocate(work, workd)
    stop 1
  end if

  h_val = 1.0d-6
  max_err_wr = 0.0d0
  max_err_wi = 0.0d0
  max_err_vr = 0.0d0
  pass = .true.

  do idir = 1, ndir
    ! Forward perturbation
    do j = 1, n
      do i = 1, n
        a_tmp(i,j) = a_orig(i,j) + h_val * ad(idir, i, j)
      end do
    end do
    call dgeevx('N', 'V', 'V', 'N', n, a_tmp, lda, wr_fwd, wi_fwd, &
                vl_fwd, ldvl, vr_fwd, ldvr, ilo, ihi, scale_arr, abnrm, &
                rconde, rcondv, work, lwork, iwork, info_fd)
    if (info_fd /= 0) cycle

    ! Backward perturbation
    do j = 1, n
      do i = 1, n
        a_tmp(i,j) = a_orig(i,j) - h_val * ad(idir, i, j)
      end do
    end do
    call dgeevx('N', 'V', 'V', 'N', n, a_tmp, lda, wr_bwd, wi_bwd, &
                vl_bwd, ldvl, vr_bwd, ldvr, ilo, ihi, scale_arr, abnrm, &
                rconde, rcondv, work, lwork, iwork, info_fd)
    if (info_fd /= 0) cycle

    call match_eigs_dp(n, wr, wi, wr_fwd, wi_fwd, perm_fwd)
    call match_eigs_dp(n, wr, wi, wr_bwd, wi_bwd, perm_bwd)

    ! --- Check eigenvalue derivatives (all eigenvalues) ---
    do i = 1, n
      wrd_fd = (wr_fwd(perm_fwd(i)) - wr_bwd(perm_bwd(i))) / (2.0d0 * h_val)
      ref_val = max(abs(wrd(idir, i)), abs(wrd_fd), 1.0d-12)
      rel_err = abs(wrd_fd - wrd(idir, i)) / ref_val
      max_err_wr = max(max_err_wr, rel_err)

      if (abs(wi(i)) > 1.0d-8) then
        wid_fd = (wi_fwd(perm_fwd(i)) - wi_bwd(perm_bwd(i))) / (2.0d0 * h_val)
        ref_val = max(abs(wid(idir, i)), abs(wid_fd), 1.0d-12)
        rel_err = abs(wid_fd - wid(idir, i)) / ref_val
        max_err_wi = max(max_err_wi, rel_err)
      end if
    end do

    ! --- Check right eigenvector derivatives (all eigenvalues) ---
    i = 1
    do while (i <= n)
      if (abs(wi(i)) < 1.0d-8) then
        ! --- Real eigenvalue i ---
        ! Sign-align FD eigenvectors to base
        kk = perm_fwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j, kk) * vr(j, i)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_fwd(j, kk) = -vr_fwd(j, kk)
          end do
        end if

        kk = perm_bwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j, kk) * vr(j, i)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_bwd(j, kk) = -vr_bwd(j, kk)
          end do
        end if

        ! Project out v_i component from both analytical and FD
        vnorm_sq = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j, i)**2
        end do

        proj_a = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j, i) * vrd(idir, j, i)
        end do
        proj_a = proj_a / vnorm_sq

        proj_f = 0.0d0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0d0*h_val)
          proj_f = proj_f + vr(j, i) * fd_val
        end do
        proj_f = proj_f / vnorm_sq

        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0d0*h_val)
          ad_re = vrd(idir, j, i) - proj_a * vr(j, i)
          fd_re = fd_val - proj_f * vr(j, i)
          col_err = col_err + (fd_re - ad_re)**2
          col_ref = col_ref + ad_re**2
          col_fd = col_fd + fd_re**2
        end do
        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err

        i = i + 1
      else
        ! --- Complex conjugate pair at (i, i+1) ---
        ! Phase-align perturbed eigenvectors using full complex rotation
        kk = perm_fwd(i)
        proj_a = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j,i)*vr_fwd(j,kk) &
                           + vr(j,i+1)*vr_fwd(j,kk+1)
          proj_f = proj_f + vr(j,i)*vr_fwd(j,kk+1) &
                           - vr(j,i+1)*vr_fwd(j,kk)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0d-30) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_fwd(j,kk) + ci1*vr_fwd(j,kk+1)
            fd_im = cr1*vr_fwd(j,kk+1) - ci1*vr_fwd(j,kk)
            vr_fwd(j,kk) = fd_re
            vr_fwd(j,kk+1) = fd_im
          end do
        end if

        kk = perm_bwd(i)
        proj_a = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j,i)*vr_bwd(j,kk) &
                           + vr(j,i+1)*vr_bwd(j,kk+1)
          proj_f = proj_f + vr(j,i)*vr_bwd(j,kk+1) &
                           - vr(j,i+1)*vr_bwd(j,kk)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0d-30) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_bwd(j,kk) + ci1*vr_bwd(j,kk+1)
            fd_im = cr1*vr_bwd(j,kk+1) - ci1*vr_bwd(j,kk)
            vr_bwd(j,kk) = fd_re
            vr_bwd(j,kk+1) = fd_im
          end do
        end if

        ! Complex gauge projection
        vnorm_sq = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j, i)**2 + vr(j, i+1)**2
        end do

        ! Analytical: conj(v)^T * dv_analytical (real and imag parts)
        proj_a = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j, i)*vrd(idir, j, i) &
                          + vr(j, i+1)*vrd(idir, j, i+1)
          proj_f = proj_f + vr(j, i)*vrd(idir, j, i+1) &
                          - vr(j, i+1)*vrd(idir, j, i)
        end do

        ! FD: conj(v)^T * dv_fd (real and imag parts)
        dot_val = 0.0d0
        fd_val = 0.0d0
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0d0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) / (2.0d0*h_val)
          dot_val = dot_val + vr(j, i)*fd_re + vr(j, i+1)*fd_im
          fd_val = fd_val + vr(j, i)*fd_im - vr(j, i+1)*fd_re
        end do

        ! Compute projected error for both columns
        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0d0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) / (2.0d0*h_val)
          ! Projected analytical
          ad_re = vrd(idir, j, i) &
            - (proj_a*vr(j, i) - proj_f*vr(j, i+1))/vnorm_sq
          ad_im = vrd(idir, j, i+1) &
            - (proj_a*vr(j, i+1) + proj_f*vr(j, i))/vnorm_sq
          ! Projected FD
          cr1 = fd_re &
            - (dot_val*vr(j, i) - fd_val*vr(j, i+1))/vnorm_sq
          ci1 = fd_im &
            - (dot_val*vr(j, i+1) + fd_val*vr(j, i))/vnorm_sq
          col_err = col_err + (cr1 - ad_re)**2 + (ci1 - ad_im)**2
          col_ref = col_ref + ad_re**2 + ad_im**2
          col_fd = col_fd + cr1**2 + ci1**2
        end do

        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err

        i = i + 2
      end if
    end do
  end do

  write(*,*) 'Max rel error (WR):', max_err_wr
  write(*,*) 'Max rel error (WI):', max_err_wi
  write(*,*) 'Max rel error (VR):', max_err_vr

  if (max_err_wr > 1.0d-3) then
    write(*,*) 'FAIL: WR derivative error too large'
    pass = .false.
  end if
  if (max_err_wi > 1.0d-3) then
    write(*,*) 'FAIL: WI derivative error too large'
    pass = .false.
  end if
  if (max_err_vr > 1.0d-2) then
    write(*,*) 'FAIL: VR derivative error too large'
    pass = .false.
  end if

  if (pass) then
    write(*,*) 'All tests completed successfully!'
  else
    write(*,*) 'FAIL: See errors above.'
    deallocate(work, workd)
    stop 1
  end if
  deallocate(work, workd)
end program test_dgeevx_dv

subroutine match_eigs_dp(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(in) :: wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(out) :: perm(n_in)

  integer :: i, j, best_j
  double precision :: dist, best_dist
  logical :: used(n_in)

  used = .false.
  do i = 1, n_in
    best_dist = 1.0d30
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
end subroutine
