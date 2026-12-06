! Test program for DGEEV_DV: vector forward-mode derivatives.
! Validates eigenvalue derivatives (WR, WI) and eigenvector derivatives (VR)
! for all eigenvalues including complex conjugate pairs.
program test_dgeev_dv
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none
  external :: dgeev, dgeev_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 6, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, info_fd, lwork, i, j, k, idir, ii
  integer :: iseed(4)
  integer :: perm_fwd(n), perm_bwd(n)

  double precision :: a(lda,n), ad(ndir, lda, n)
  double precision :: wr(n), wi(n), wrd(ndir, n), wid(ndir, n)
  double precision :: vl(ldvl,n), vr(ldvr,n)
  double precision :: vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  double precision :: a_orig(lda,n), a_fwd(lda,n), a_bwd(lda,n)
  double precision :: wr_fwd(n), wi_fwd(n), wr_bwd(n), wi_bwd(n)
  double precision :: vl_fwd(ldvl,n), vr_fwd(ldvr,n)
  double precision :: vl_bwd(ldvl,n), vr_bwd(ldvr,n)
  double precision, allocatable :: work(:), workd(:,:)

  double precision :: rval(1), h_val, wrd_fd, wid_fd, ref_val, rel_err
  double precision :: max_err_wr, max_err_wi, max_err_vr
  double precision :: dot_val, fd_val
  double precision :: col_err, col_ref, col_fd
  double precision :: proj_a, proj_f, vnorm_sq
  double precision :: fd_re, fd_im, ad_re, ad_im
  double precision :: cr1, ci1
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/2476, 1157, 3592, 87/)

  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      a_orig(i,j) = 2.0d0*rval(1) - 1.0d0
    end do
  end do
  call make_well_separated_general_dp(a_orig, lda, n)

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad(idir, i, j) = 1.0d-3 * (2.0d0*rval(1) - 1.0d0)
      end do
    end do
  end do

  a = a_orig
  call dgeev_dv('V','V',n,a,ad,lda,wr,wrd,wi,wid,vl,vld,ldvl,vr,vrd,ldvr, &
                work,workd,lwork,info,ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DGEEV_DV info =', info
    deallocate(work, workd)
    stop 1
  end if

  h_val = 1.0d-6
  max_err_wr = 0.0d0
  max_err_wi = 0.0d0
  max_err_vr = 0.0d0
  pass = .true.

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        a_fwd(i,j) = a_orig(i,j) + h_val * ad(idir, i, j)
        a_bwd(i,j) = a_orig(i,j) - h_val * ad(idir, i, j)
      end do
    end do

    call dgeev('V','V',n,a_fwd,lda,wr_fwd,wi_fwd,vl_fwd,ldvl,vr_fwd,ldvr, &
               work,lwork,info_fd)
    if (info_fd /= 0) then
      write(*,*) 'WARN: DGEEV (+h) info =', info_fd, ' dir=', idir
      cycle
    end if
    call dgeev('V','V',n,a_bwd,lda,wr_bwd,wi_bwd,vl_bwd,ldvl,vr_bwd,ldvr, &
               work,lwork,info_fd)
    if (info_fd /= 0) then
      write(*,*) 'WARN: DGEEV (-h) info =', info_fd, ' dir=', idir
      cycle
    end if

    call match_eigs_dp(n, wr, wi, wr_fwd, wi_fwd, perm_fwd)
    call match_eigs_dp(n, wr, wi, wr_bwd, wi_bwd, perm_bwd)

    ! --- Check eigenvalue derivatives ---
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

    ! --- Check right eigenvector derivatives ---
    ii = 1
    do while (ii <= n)
      if (abs(wi(ii)) < 1.0d-8) then
        ! --- Real eigenvalue ii ---
        k = perm_fwd(ii)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j, k) * vr(j, ii)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_fwd(j, k) = -vr_fwd(j, k)
          end do
        end if

        k = perm_bwd(ii)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j, k) * vr(j, ii)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_bwd(j, k) = -vr_bwd(j, k)
          end do
        end if

        vnorm_sq = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j,ii)**2
        end do

        proj_a = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j,ii) * vrd(idir, j, ii)
        end do
        proj_a = proj_a / vnorm_sq

        proj_f = 0.0d0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) &
                   / (2.0d0*h_val)
          proj_f = proj_f + vr(j,ii) * fd_val
        end do
        proj_f = proj_f / vnorm_sq

        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) &
                   / (2.0d0*h_val)
          ad_re = vrd(idir, j, ii) - proj_a * vr(j, ii)
          fd_re = fd_val - proj_f * vr(j, ii)
          col_err = col_err + (fd_re - ad_re)**2
          col_ref = col_ref + ad_re**2
          col_fd = col_fd + fd_re**2
        end do
        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err

        ii = ii + 1
      else
        ! --- Complex conjugate pair at (ii, ii+1) ---
        ! Phase-align perturbed eigenvectors using full complex rotation
        k = perm_fwd(ii)
        proj_a = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j,ii)*vr_fwd(j,k) &
                           + vr(j,ii+1)*vr_fwd(j,k+1)
          proj_f = proj_f + vr(j,ii)*vr_fwd(j,k+1) &
                           - vr(j,ii+1)*vr_fwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0d-30) then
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
        proj_a = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          proj_a = proj_a + vr(j,ii)*vr_bwd(j,k) &
                           + vr(j,ii+1)*vr_bwd(j,k+1)
          proj_f = proj_f + vr(j,ii)*vr_bwd(j,k+1) &
                           - vr(j,ii+1)*vr_bwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0d-30) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_bwd(j,k) + ci1*vr_bwd(j,k+1)
            fd_im = cr1*vr_bwd(j,k+1) - ci1*vr_bwd(j,k)
            vr_bwd(j,k) = fd_re
            vr_bwd(j,k+1) = fd_im
          end do
        end if

        vnorm_sq = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j,ii)**2 + vr(j,ii+1)**2
        end do

        ! Analytical projection: conj(v)^T * dv_analytical
        proj_a = 0.0d0  ! real part
        proj_f = 0.0d0  ! imag part
        do j = 1, n
          proj_a = proj_a + vr(j,ii)*vrd(idir,j,ii) &
                          + vr(j,ii+1)*vrd(idir,j,ii+1)
          proj_f = proj_f + vr(j,ii)*vrd(idir,j,ii+1) &
                          - vr(j,ii+1)*vrd(idir,j,ii)
        end do

        ! FD projection: conj(v)^T * dv_fd
        dot_val = 0.0d0  ! real part
        fd_val = 0.0d0   ! imag part
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) &
                  / (2.0d0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(ii)+1) - vr_bwd(j, perm_bwd(ii)+1)) &
                  / (2.0d0*h_val)
          dot_val = dot_val + vr(j,ii)*fd_re + vr(j,ii+1)*fd_im
          fd_val = fd_val + vr(j,ii)*fd_im - vr(j,ii+1)*fd_re
        end do

        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(ii)) - vr_bwd(j, perm_bwd(ii))) &
                  / (2.0d0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(ii)+1) - vr_bwd(j, perm_bwd(ii)+1)) &
                  / (2.0d0*h_val)
          ! Projected analytical
          ad_re = vrd(idir,j,ii) &
            - (proj_a*vr(j,ii) - proj_f*vr(j,ii+1))/vnorm_sq
          ad_im = vrd(idir,j,ii+1) &
            - (proj_a*vr(j,ii+1) + proj_f*vr(j,ii))/vnorm_sq
          ! Projected FD
          cr1 = fd_re &
            - (dot_val*vr(j,ii) - fd_val*vr(j,ii+1))/vnorm_sq
          ci1 = fd_im &
            - (dot_val*vr(j,ii+1) + fd_val*vr(j,ii))/vnorm_sq
          col_err = col_err + (cr1 - ad_re)**2 + (ci1 - ad_im)**2
          col_ref = col_ref + ad_re**2 + ad_im**2
          col_fd = col_fd + cr1**2 + ci1**2
        end do

        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err

        ii = ii + 2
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
    deallocate(work, workd)
    stop 1
  end if
  deallocate(work, workd)
end program test_dgeev_dv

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
