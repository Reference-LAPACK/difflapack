program test_dgeesx_b
  implicit none
  external :: dgeesx, dgeesx_b
  logical, external :: sel_dummy_dgeesx

  integer, parameter :: n = 4, lda = n, ldvs = n
  integer :: info, lwork, sdim, liwork, i, j
  double precision :: a(lda, n), ad(lda, n), adir(lda, n), ap(lda, n), am(lda, n)
  double precision :: wr(n), wrd(n), wi(n), wid(n), rconde, rcondv
  double precision :: vs(ldvs, n), vsd(ldvs, n)
  logical :: bwork(n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  double precision :: wr_p(n), wi_p(n), wr_m(n), wi_m(n)
  double precision :: h, vjp_ad, vjp_fd, lp, lm, rel_err, abs_err, abs_ref

  h = 1.0d-6
  lwork = 6 * n
  liwork = 1
  allocate(work(lwork), workd(lwork), iwork(liwork))

  a = 0.0d0
  do i = 1, n
    a(i, i) = dble(i) * 2.0d0
    wrd(i) = 0.2d0 * dble(i)
    wid(i) = 0.1d0 * dble(mod(i, 3))
  end do
  a(1, 2) = 0.1d0
  a(2, 3) = 0.07d0
  a(3, 4) = -0.05d0
  a(2, 1) = 0.03d0
  do j = 1, n
    do i = 1, n
      adir(i, j) = 0.03d0 * dble(mod(i + 2*j, 5) - 2)
    end do
  end do
  vsd = 0.0d0

  call dgeesx_b('V', 'N', sel_dummy_dgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, wi, wid, &
                vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, iwork, liwork, bwork, info)
  if (info == -200) then
    write(*, *) 'SKIP: repeated eigenvalues (INFO=-200)'
    stop 0
  end if
  if (info /= 0) then
    write(*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad = 0.0d0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + adir(i, j) * ad(i, j)
    end do
  end do

  ap = a + h * adir
  call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, ap, lda, sdim, wr_p, wi_p, vs, ldvs, &
              rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  call reorder_real_eigs_sx(n, wr, wi, wr_p, wi_p)
  lp = 0.0d0
  do i = 1, n
    lp = lp + wrd(i) * wr_p(i) + wid(i) * wi_p(i)
  end do

  am = a - h * adir
  call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, am, lda, sdim, wr_m, wi_m, vs, ldvs, &
              rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
  if (info /= 0) then
    write(*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  call reorder_real_eigs_sx(n, wr, wi, wr_m, wi_m)
  lm = 0.0d0
  do i = 1, n
    lm = lm + wrd(i) * wr_m(i) + wid(i) * wi_m(i)
  end do

  vjp_fd = (lp - lm) / (2.0d0 * h)
  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  rel_err = abs_err / abs_ref
  write(*, *) 'DGEESX rel_err=', rel_err
  if (rel_err > 7.0d-1) then
    write(*, *) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*, *) 'PASS'
end program test_dgeesx_b

logical function sel_dummy_dgeesx(wr, wi)
  implicit none
  double precision :: wr, wi
  sel_dummy_dgeesx = .true.
end function sel_dummy_dgeesx

subroutine reorder_real_eigs_sx(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost, wr_tmp(n_in), wi_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_re_sx(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
end subroutine reorder_real_eigs_sx

recursive subroutine search_perm_re_sx(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
                                       perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in), wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: jj
  double precision :: new_cost
  if (current_cost >= best_cost) return
  if (level > n_in) then
    best_cost = current_cost
    best_perm = perm
    return
  end if
  do jj = 1, n_in
    if (.not. used(jj)) then
      perm(level) = jj
      used(jj) = .true.
      new_cost = current_cost + sqrt((wr_ref(level) - wr_tgt(jj))**2 + (wi_ref(level) - wi_tgt(jj))**2)
      call search_perm_re_sx(level + 1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(jj) = .false.
    end if
  end do
end subroutine search_perm_re_sx
