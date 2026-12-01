!  CGELSD_B: Reverse-mode adjoint for CGELSD (SVD-based least squares).
!
!  Runs CGESDD internally to get the primal SVD (U, S, VT) and solution.
!  Given cotangent X_bar on X and S_bar on S, computes A_bar, B_bar via:
!    W  = V_r * S_r^{-2} * V_r^T * X_bar   (pseudoinverse solve)
!    B_bar = A_orig * W
!    A_bar = -B_bar * X^T + resid * W^T
!  plus the SVD adjoint contribution from S_bar:
!    A_bar += U * diag(S_bar) * VT
!
!  On entry BDB(1:n,:) = X_bar; on exit BDB = B_bar.
!  On entry SBAR = S_bar; on exit SBAR is consumed.
!  ADB is overwritten with A_bar.
!
!  =====================================================================
SUBROUTINE CGELSD_B(m, n, nrhs, a, adb, lda, b, bdb, ldb, s, sbar, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  REAL, INTENT(IN) :: rcond
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)
  REAL, INTENT(OUT) :: s(*)
  REAL, INTENT(IN) :: sbar(*)

  INTEGER :: k, r, i, j, lwk, info_sv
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
  COMPLEX, ALLOCATABLE :: w(:,:), bbar(:,:), tmp(:,:)
  COMPLEX, ALLOCATABLE :: sdiag(:,:)

  EXTERNAL :: CGESDD, CGEMM, SLAMCH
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
    DO j = 1, n
      DO i = 1, m
        adb(i, j) = 0.0e0
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bdb(i, j) = 0.0e0
        b(i, j) = 0.0e0
      END DO
    END DO
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Compute primal X = V_r * S_r^{-1} * U_r^T * B
  ALLOCATE(c(r, nrhs), d(r, nrhs))
  CALL CGEMM('C', 'N', r, nrhs, m, (1.0e0, 0.0e0), u, m, b_save, ldb, (0.0e0, 0.0e0), c, r)
  DO j = 1, nrhs
    DO i = 1, r
      d(i, j) = c(i, j) / s(i)
    END DO
  END DO
  CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, d, r, (0.0e0, 0.0e0), b, ldb)

  ! Compute residual: resid = B_orig - A_orig * X
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), a_save, lda, b, ldb, (1.0e0, 0.0e0), resid, m)

  DEALLOCATE(b_save, c, d)

  ! W = V_r * S_r^{-2} * V_r^T * X_bar
  ALLOCATE(w(n, nrhs), tmp(r, nrhs))
  ! tmp = VT(1:r,:) * X_bar(1:n,:) — only first n rows of bdb are X_bar
  CALL CGEMM('N', 'N', r, nrhs, n, (1.0e0, 0.0e0), vt, k, bdb, ldb, (0.0e0, 0.0e0), tmp, r)
  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO
  CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, tmp, r, (0.0e0, 0.0e0), w, n)
  DEALLOCATE(tmp)

  ! B_bar = A_orig * W
  ALLOCATE(bbar(m, nrhs))
  CALL CGEMM('N', 'N', m, nrhs, n, (1.0e0, 0.0e0), a_save, lda, w, n, (0.0e0, 0.0e0), bbar, m)

  ! A_bar = -B_bar * X^T + resid * W^T
  CALL CGEMM('N', 'T', m, n, nrhs, (-1.0e0, 0.0e0), bbar, m, b, ldb, (0.0e0, 0.0e0), adb, lda)
  CALL CGEMM('N', 'T', m, n, nrhs, (1.0e0, 0.0e0), resid, m, w, n, (1.0e0, 0.0e0), adb, lda)

  ! Add S_bar contribution: A_bar += U * diag(S_bar) * VT
  ALLOCATE(sdiag(k, n))
  DO j = 1, n
    DO i = 1, k
      sdiag(i, j) = sbar(i) * vt(i, j)
    END DO
  END DO
  CALL CGEMM('N', 'N', m, n, k, (1.0e0, 0.0e0), u, m, sdiag, k, (1.0e0, 0.0e0), adb, lda)
  DEALLOCATE(sdiag)

  ! Copy B_bar to output
  DO j = 1, nrhs
    DO i = 1, m
      bdb(i, j) = bbar(i, j)
    END DO
  END DO

  ! Zero X in B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0e0
    END DO
  END DO

  DEALLOCATE(a_save, resid, u, vt, w, bbar)

END SUBROUTINE CGELSD_B
