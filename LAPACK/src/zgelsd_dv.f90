!  ZGELSD_DV: Vector forward-mode tangent for ZGELSD.
!
!  One primal SVD, then per-direction implicit differentiation.
!  AD(ndir, lda, n), BD(ndir, ldb, nrhs), SD(ndir, *).
!
!  =====================================================================
SUBROUTINE ZGELSD_DV(m, n, nrhs, a, ad, lda, b, bd, ldb, s, sd, rcond, rank, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)
  DOUBLE PRECISION, INTENT(OUT) :: s(*), sd(ndir, *)

  INTEGER :: k, r, i, j, idir, lwk, info_sv
  DOUBLE PRECISION :: rcond_use, smin
  DOUBLE COMPLEX :: wq(1)
  DOUBLE PRECISION :: rwork_q(1)
  INTEGER :: iwork_q(1)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork(:)
  INTEGER, ALLOCATABLE :: iwork(:)
  DOUBLE COMPLEX, ALLOCATABLE :: a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: u(:,:), vt(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: c(:,:), d(:,:), resid(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: ad_dir(:,:), bd_dir(:,:), rhs(:,:), tmp(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: utv(:,:)

  EXTERNAL :: ZGESDD, ZGEMM, ZGEMV, DLAMCH
  DOUBLE PRECISION :: DLAMCH

  info = 0
  k = MIN(m, n)

  ALLOCATE(a_save(lda, n), b_save(ldb, nrhs))
  DO j = 1, n
    DO i = 1, m
      a_save(i, j) = a(i, j)
    END DO
  END DO
  DO j = 1, nrhs
    DO i = 1, m
      b_save(i, j) = b(i, j)
    END DO
  END DO

  ! Run primal SVD
  ALLOCATE(u(m, k), vt(k, n))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL ZGESDD('S', m, n, a, lda, s, u, m, vt, k, wq, -1, rwork_q, iwork_q, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF
  lwk = MAX(1, INT(DBLE(wq(1))))
  ALLOCATE(work(lwk))
  ALLOCATE(rwork(5*k*k + 7*k), iwork(8*k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL ZGESDD('S', m, n, a, lda, s, u, m, vt, k, work, lwk, rwork, iwork, info_sv)
  DEALLOCATE(work, rwork, iwork)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Determine rank
  IF (rcond < 0.0d0) THEN
    rcond_use = DLAMCH('E') * MAX(m, n)
  ELSE
    rcond_use = rcond
  END IF
  IF (k > 0) THEN
    smin = rcond_use * s(1)
  ELSE
    smin = 0.0d0
  END IF
  rank = 0
  DO i = 1, k
    IF (s(i) > smin) THEN
      rank = rank + 1
    ELSE
      EXIT
    END IF
  END DO
  r = rank

  IF (r == 0) THEN
    DO j = 1, nrhs
      DO i = 1, MAX(m, n)
        b(i, j) = 0.0d0
      END DO
    END DO
    DO idir = 1, ndir
      DO j = 1, nrhs
        DO i = 1, MAX(m, n)
          bd(idir, i, j) = 0.0d0
        END DO
      END DO
      DO i = 1, k
        sd(idir, i) = 0.0d0
      END DO
    END DO
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Compute primal X
  ALLOCATE(c(r, nrhs), d(r, nrhs))
  CALL ZGEMM('C', 'N', r, nrhs, m, (1.0d0, 0.0d0), u, m, b_save, ldb, (0.0d0, 0.0d0), c, r)
  DO j = 1, nrhs
    DO i = 1, r
      d(i, j) = c(i, j) / s(i)
    END DO
  END DO
  CALL ZGEMM('C', 'N', n, nrhs, r, (1.0d0, 0.0d0), vt, k, d, r, (0.0d0, 0.0d0), b, ldb)

  ! Compute residual
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0, 0.0d0), a_save, lda, b, ldb, (1.0d0, 0.0d0), resid, m)

  ! Precompute U^T * V for dS (k×k matrix, only diagonal needed)
  ! dS(i) = u_i^T * dA * v_i = sum_pq u(p,i) * dA(p,q) * vt(i,q)

  DEALLOCATE(c, d)

  ! Loop over directions
  ALLOCATE(ad_dir(lda, n), bd_dir(ldb, nrhs), rhs(n, nrhs), tmp(r, nrhs))

  DO idir = 1, ndir
    ! Extract direction
    DO j = 1, n
      DO i = 1, m
        ad_dir(i, j) = ad(idir, i, j)
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO

    ! Compute dS(i) = u_i^T * dA * v_i
    DO i = 1, k
      ALLOCATE(utv(n, 1))
      CALL ZGEMV('C', m, n, (1.0d0, 0.0d0), ad_dir, lda, u(1,i), 1, (0.0d0, 0.0d0), utv, 1)
      sd(idir, i) = 0.0d0
      DO j = 1, n
        sd(idir, i) = sd(idir, i) + DBLE(DCONJG(utv(j,1)) * DCONJG(vt(i, j)))
      END DO
      DEALLOCATE(utv)
    END DO

    ! bd_dir = dB - dA * X
    CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0, 0.0d0), ad_dir, lda, b, ldb, (1.0d0, 0.0d0), bd_dir, ldb)

    ! rhs = A_orig^T * bd_dir + dA^T * resid
    CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0, 0.0d0), a_save, lda, bd_dir, ldb, (0.0d0, 0.0d0), rhs, n)
    CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0, 0.0d0), ad_dir, lda, resid, m, (1.0d0, 0.0d0), rhs, n)

    ! dX = V_r * S_r^{-2} * V_r^T * rhs
    CALL ZGEMM('N', 'N', r, nrhs, n, (1.0d0, 0.0d0), vt, k, rhs, n, (0.0d0, 0.0d0), tmp, r)
    DO j = 1, nrhs
      DO i = 1, r
        tmp(i, j) = tmp(i, j) / (s(i) * s(i))
      END DO
    END DO
    CALL ZGEMM('C', 'N', n, nrhs, r, (1.0d0, 0.0d0), vt, k, tmp, r, (0.0d0, 0.0d0), bd_dir, ldb)

    ! Store results
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = bd_dir(i, j)
      END DO
      DO i = n + 1, m
        bd(idir, i, j) = 0.0d0
      END DO
    END DO
  END DO

  ! Zero out B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(a_save, b_save, resid, u, vt, ad_dir, bd_dir, rhs, tmp)

END SUBROUTINE ZGELSD_DV
