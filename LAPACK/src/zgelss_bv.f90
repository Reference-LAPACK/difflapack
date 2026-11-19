!  ZGELSS_BV: Vector reverse-mode for ZGELSS.
!
!  One primal SVD, then per-direction reverse via implicit differentiation.
!  ADB(ndir, lda, n), BDB(ndir, ldb, nrhs), SBAR(ndir, *).
!
!  =====================================================================
SUBROUTINE ZGELSS_BV(m, n, nrhs, a, adb, lda, b, bdb, ldb, s, sbar, rcond, rank, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)
  DOUBLE PRECISION, INTENT(OUT) :: s(*)
  DOUBLE PRECISION, INTENT(IN) :: sbar(ndir, *)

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
  DOUBLE COMPLEX, ALLOCATABLE :: w(:,:), bbar(:,:), tmp(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: xbar(:,:), sdiag(:,:), atmp(:,:)

  EXTERNAL :: ZGESDD, ZGEMM, DLAMCH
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
      DO i = 1, m
        b(i, j) = 0.0d0
      END DO
    END DO
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, m
          adb(idir, i, j) = 0.0d0
        END DO
      END DO
      DO j = 1, nrhs
        DO i = 1, m
          bdb(idir, i, j) = 0.0d0
        END DO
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

  DEALLOCATE(b_save, c, d)

  ! Loop over directions
  DO idir = 1, ndir
    ALLOCATE(xbar(n, nrhs), w(n, nrhs), bbar(m, nrhs), tmp(r, nrhs), atmp(lda, n))

    ! Extract X_bar from bdb(idir, 1:n, :)
    DO j = 1, nrhs
      DO i = 1, n
        xbar(i, j) = bdb(idir, i, j)
      END DO
    END DO

    ! W = V_r * S_r^{-2} * V_r^T * X_bar
    CALL ZGEMM('N', 'N', r, nrhs, n, (1.0d0, 0.0d0), vt, k, xbar, n, (0.0d0, 0.0d0), tmp, r)
    DO j = 1, nrhs
      DO i = 1, r
        tmp(i, j) = tmp(i, j) / (s(i) * s(i))
      END DO
    END DO
    CALL ZGEMM('C', 'N', n, nrhs, r, (1.0d0, 0.0d0), vt, k, tmp, r, (0.0d0, 0.0d0), w, n)

    ! B_bar = A_orig * W
    CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0, 0.0d0), a_save, lda, w, n, (0.0d0, 0.0d0), bbar, m)

    ! A_bar = -B_bar * X^T + resid * W^T
    CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0, 0.0d0), bbar, m, b, ldb, (0.0d0, 0.0d0), atmp, lda)
    CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0, 0.0d0), resid, m, w, n, (1.0d0, 0.0d0), atmp, lda)

    ! Add S_bar contribution: A_bar += U * diag(sbar(idir,:)) * VT
    ALLOCATE(sdiag(k, n))
    DO j = 1, n
      DO i = 1, k
        sdiag(i, j) = sbar(idir, i) * vt(i, j)
      END DO
    END DO
    CALL ZGEMM('N', 'N', m, n, k, (1.0d0, 0.0d0), u, m, sdiag, k, (1.0d0, 0.0d0), atmp, lda)
    DEALLOCATE(sdiag)

    ! Store results
    DO j = 1, n
      DO i = 1, m
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bdb(idir, i, j) = bbar(i, j)
      END DO
    END DO

    DEALLOCATE(xbar, w, bbar, tmp, atmp)
  END DO

  ! Zero out B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(a_save, resid, u, vt)

END SUBROUTINE ZGELSS_BV
