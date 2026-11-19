!  CGELSD_DV: Vector forward-mode tangent for CGELSD.
!
!  One primal SVD, then per-direction implicit differentiation.
!  AD(ndir, lda, n), BD(ndir, ldb, nrhs), SD(ndir, *).
!
!  =====================================================================
SUBROUTINE CGELSD_DV(m, n, nrhs, a, ad, lda, b, bd, ldb, s, sd, rcond, rank, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: rank, info
  REAL, INTENT(IN) :: rcond
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)
  REAL, INTENT(OUT) :: s(*), sd(ndir, *)

  INTEGER :: k, r, i, j, idir, lwk, info_sv
  REAL :: rcond_use, smin
  COMPLEX :: wq(1)
  REAL :: rwork_q(1)
  COMPLEX, ALLOCATABLE :: work(:)
  REAL, ALLOCATABLE :: rwork(:)
  INTEGER :: iwork_q(1)
  INTEGER, ALLOCATABLE :: iwork_svd(:)
  COMPLEX, ALLOCATABLE :: a_save(:,:), b_save(:,:)
  COMPLEX, ALLOCATABLE :: u(:,:), vt(:,:)
  COMPLEX, ALLOCATABLE :: c(:,:), d(:,:), resid(:,:)
  COMPLEX, ALLOCATABLE :: ad_dir(:,:), bd_dir(:,:), rhs(:,:), tmp(:,:)
  COMPLEX, ALLOCATABLE :: utv(:,:)

  EXTERNAL :: CGESDD, CGEMM, CGEMV, SLAMCH
  REAL :: SLAMCH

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
  CALL CGESDD('S', m, n, a, lda, s, u, m, vt, k, wq, -1, rwork_q, iwork_q, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF
  lwk = MAX(1, INT(REAL(wq(1))))
  ALLOCATE(work(lwk))
  ALLOCATE(rwork(5*k*k + 7*k), iwork_svd(8*k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL CGESDD('S', m, n, a, lda, s, u, m, vt, k, work, lwk, rwork, iwork_svd, info_sv)
  DEALLOCATE(work, rwork, iwork_svd)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Determine rank
  IF (rcond < 0.0e0) THEN
    rcond_use = SLAMCH('E') * MAX(m, n)
  ELSE
    rcond_use = rcond
  END IF
  IF (k > 0) THEN
    smin = rcond_use * s(1)
  ELSE
    smin = 0.0e0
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
        b(i, j) = 0.0e0
      END DO
    END DO
    DO idir = 1, ndir
      DO j = 1, nrhs
        DO i = 1, MAX(m, n)
          bd(idir, i, j) = 0.0e0
        END DO
      END DO
      DO i = 1, k
        sd(idir, i) = 0.0e0
      END DO
    END DO
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Compute primal X
  ALLOCATE(c(r, nrhs), d(r, nrhs))
  CALL CGEMM('C', 'N', r, nrhs, m, (1.0e0, 0.0e0), u, m, b_save, ldb, (0.0e0, 0.0e0), c, r)
  DO j = 1, nrhs
    DO i = 1, r
      d(i, j) = c(i, j) / s(i)
    END DO
  END DO
  CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, d, r, (0.0e0, 0.0e0), b, ldb)

  ! Compute residual
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), a_save, lda, b, ldb, (1.0e0, 0.0e0), resid, m)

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
      CALL CGEMV('C', m, n, (1.0e0, 0.0e0), ad_dir, lda, u(1,i), 1, (0.0e0, 0.0e0), utv, 1)
      sd(idir, i) = 0.0e0
      DO j = 1, n
        sd(idir, i) = sd(idir, i) + REAL(CONJG(utv(j,1)) * CONJG(vt(i, j)))
      END DO
      DEALLOCATE(utv)
    END DO

    ! bd_dir = dB - dA * X
    CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), ad_dir, lda, b, ldb, (1.0e0, 0.0e0), bd_dir, ldb)

    ! rhs = A_orig^T * bd_dir + dA^T * resid
    CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), a_save, lda, bd_dir, ldb, (0.0e0, 0.0e0), rhs, n)
    CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), ad_dir, lda, resid, m, (1.0e0, 0.0e0), rhs, n)

    ! dX = V_r * S_r^{-2} * V_r^T * rhs
    CALL CGEMM('N', 'N', r, nrhs, n, (1.0e0, 0.0e0), vt, k, rhs, n, (0.0e0, 0.0e0), tmp, r)
    DO j = 1, nrhs
      DO i = 1, r
        tmp(i, j) = tmp(i, j) / (s(i) * s(i))
      END DO
    END DO
    CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, tmp, r, (0.0e0, 0.0e0), bd_dir, ldb)

    ! Store results
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = bd_dir(i, j)
      END DO
      DO i = n + 1, m
        bd(idir, i, j) = 0.0e0
      END DO
    END DO
  END DO

  ! Zero out B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0e0
    END DO
  END DO

  DEALLOCATE(a_save, b_save, resid, u, vt, ad_dir, bd_dir, rhs, tmp)

END SUBROUTINE CGELSD_DV
