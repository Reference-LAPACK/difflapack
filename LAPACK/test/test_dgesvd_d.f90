! Scalar forward test: DGESVD_D vs central FD on singular values AND vectors.
! Tests both tall (m>n) and wide (m<n) shapes to exercise projector terms
! for rectangular matrices: (I-UU^T)dAVΣ^{-1} for dU, (I-VV^T)dA^TUΣ^{-1} for dV.
program test_dgesvd_d
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5
  double precision, parameter :: h = 1.0d-6
  double precision, parameter :: tol_s = 5.0d-5
  double precision, parameter :: tol_uv = 1.0d-3

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: dgesvd, dgesvd_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, m, n, k, iseed(4)
  double precision :: a(lda, nmax), ad(lda, nmax), a_save(lda, nmax)
  double precision :: s(kmax), sd(kmax), s_p(kmax), s_m(kmax)
  double precision :: u(ldu, kmax), du(ldu, kmax)
  double precision :: vt(ldvt, nmax), dvt(ldvt, nmax)
  double precision :: u_save(ldu, kmax), du_save(ldu, kmax)
  double precision :: vt_save(ldvt, nmax), dvt_save(ldvt, nmax)
  double precision :: u_p(ldu, kmax), u_m(ldu, kmax)
  double precision :: vt_p(ldvt, nmax), vt_m(ldvt, nmax)
  double precision, allocatable :: work(:)
  double precision :: rval(1), dot_val, col_err, col_ref, col_fd, rel_err
  double precision :: max_rel_s, max_rel_u, max_rel_vt, ref_val, fd_val
  logical :: pass

  pass = .true.
  allocate(work(1))

  do icase = 1, 2
    if (icase == 1) then
      m = 9; n = 5
      print *, 'Case 1: tall matrix (m=9, n=5, k=5)'
    else
      m = 5; n = 8
      print *, 'Case 2: wide matrix (m=5, n=8, k=5)'
    end if
    k = min(m, n)

    iseed = (/1886, MOD(1743+(100+icase)*7, 4096), &
              MOD(2098+(100+icase)*13, 4096), &
              2*MOD(663+(100+icase)*19, 2048)+1/)
    a = 0.0d0; ad = 0.0d0
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5d0) * 0.4d0
      end do
    end do
    do j = 1, min(m, n)
      a(j, j) = a(j, j) + dble(j)
    end do

    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        ad(i, j) = (rval(1) - 0.5d0) * 0.2d0
      end do
    end do

    a_save = a

    call dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, &
                work, -1, info)
    lwork = int(work(1))
    deallocate(work); allocate(work(lwork))

    a = a_save
    call dgesvd_d(jobu, jobvt, m, n, a, ad, lda, s, sd, u, du, ldu, &
                  vt, dvt, ldvt, work, lwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values', icase
      deallocate(work); allocate(work(1))
      cycle
    end if
    if (info /= 0) then
      print *, 'FAIL: DGESVD_D info =', info, ' icase =', icase
      stop 1
    end if

    u_save = u; du_save = du; vt_save = vt; dvt_save = dvt

    ! Forward FD: a + h*ad
    do j = 1, n
      do i = 1, m
        a(i, j) = a_save(i, j) + h * ad(i, j)
      end do
    end do
    call dgesvd(jobu, jobvt, m, n, a, lda, s_p, u_p, ldu, vt_p, ldvt, &
                work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGESVD (+h) info =', info
      stop 1
    end if

    ! Backward FD: a - h*ad
    do j = 1, n
      do i = 1, m
        a(i, j) = a_save(i, j) - h * ad(i, j)
      end do
    end do
    call dgesvd(jobu, jobvt, m, n, a, lda, s_m, u_m, ldu, vt_m, ldvt, &
                work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGESVD (-h) info =', info
      stop 1
    end if

    ! --- Check singular value derivatives (sd) ---
    max_rel_s = 0.0d0
    do i = 1, k
      col_err = abs((s_p(i) - s_m(i)) / (2.0d0 * h) - sd(i))
      ref_val = max(abs(sd(i)), &
                    abs((s_p(i) - s_m(i)) / (2.0d0 * h)), 1.0d-12)
      rel_err = col_err / ref_val
      max_rel_s = max(max_rel_s, rel_err)
    end do
    print *, 'Max rel error (dS vs FD):', max_rel_s
    if (max_rel_s > tol_s) then
      print *, 'FAIL: singular value tangent icase =', icase
      pass = .false.
    end if

    ! --- Check left singular vector derivatives (dU) ---
    ! Align signs: flip FD columns to match base
    do j = 1, k
      dot_val = 0.0d0
      do i = 1, m
        dot_val = dot_val + u_p(i, j) * u_save(i, j)
      end do
      if (dot_val < 0.0d0) then
        do i = 1, m
          u_p(i, j) = -u_p(i, j)
        end do
      end if
      dot_val = 0.0d0
      do i = 1, m
        dot_val = dot_val + u_m(i, j) * u_save(i, j)
      end do
      if (dot_val < 0.0d0) then
        do i = 1, m
          u_m(i, j) = -u_m(i, j)
        end do
      end if
    end do

    max_rel_u = 0.0d0
    do j = 1, k
      col_err = 0.0d0
      col_ref = 0.0d0
      col_fd = 0.0d0
      do i = 1, m
        fd_val = (u_p(i,j) - u_m(i,j)) / (2.0d0*h)
        col_err = col_err + (fd_val - du_save(i,j))**2
        col_ref = col_ref + du_save(i,j)**2
        col_fd = col_fd + fd_val**2
      end do
      col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
      rel_err = sqrt(col_err) / col_ref
      if (rel_err > max_rel_u) max_rel_u = rel_err
    end do
    print *, 'Max rel error (dU vs FD):', max_rel_u
    if (max_rel_u > tol_uv) then
      print *, 'FAIL: U tangent icase =', icase
      pass = .false.
    end if

    ! --- Check right singular vector derivatives (dVT) ---
    ! Align signs: flip FD rows of VT to match base
    do j = 1, k
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + vt_p(j, i) * vt_save(j, i)
      end do
      if (dot_val < 0.0d0) then
        do i = 1, n
          vt_p(j, i) = -vt_p(j, i)
        end do
      end if
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + vt_m(j, i) * vt_save(j, i)
      end do
      if (dot_val < 0.0d0) then
        do i = 1, n
          vt_m(j, i) = -vt_m(j, i)
        end do
      end if
    end do

    max_rel_vt = 0.0d0
    do j = 1, k
      col_err = 0.0d0
      col_ref = 0.0d0
      col_fd = 0.0d0
      do i = 1, n
        fd_val = (vt_p(j,i) - vt_m(j,i)) / (2.0d0*h)
        col_err = col_err + (fd_val - dvt_save(j,i))**2
        col_ref = col_ref + dvt_save(j,i)**2
        col_fd = col_fd + fd_val**2
      end do
      col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
      rel_err = sqrt(col_err) / col_ref
      if (rel_err > max_rel_vt) max_rel_vt = rel_err
    end do
    print *, 'Max rel error (dVT vs FD):', max_rel_vt
    if (max_rel_vt > tol_uv) then
      print *, 'FAIL: VT tangent icase =', icase
      pass = .false.
    end if

    print *, ''
    deallocate(work); allocate(work(1))
  end do

  deallocate(work)
  if (pass) then
    print *, 'PASS.'
  else
    print *, 'FAIL: See errors above.'
    stop 1
  end if
end program test_dgesvd_d
