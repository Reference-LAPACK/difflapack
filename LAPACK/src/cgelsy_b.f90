!  CGELSY_B: Reverse-mode adjoint for CGELSY (pivoted QR least squares).
!
!  Uses CGELSY for primal (X, JPVT, RANK), then CGESVD for the
!  derivative via implicit differentiation of the pseudoinverse:
!    W  = V_r * S_r^{-2} * V_r^T * X_bar
!    B_bar = A_orig * W
!    A_bar = -B_bar * X^T + resid * W^T
!
!  On entry BDB(1:n,:) = X_bar; on exit BDB = B_bar.
!  ADB is overwritten with A_bar.
!
!  =====================================================================
SUBROUTINE CGELSY_B(m, n, nrhs, a, adb, lda, b, bdb, ldb, jpvt, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  REAL, INTENT(IN) :: rcond
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: adb(lda, *)
  COMPLEX, INTENT(INOUT) :: bdb(ldb, *)
  INTEGER, INTENT(INOUT) :: jpvt(*)

  INTEGER :: k, r, i, j, lwk, lwk_sy, info_sv
  COMPLEX :: wq(1)
  REAL :: rwork_q(1)
  REAL, ALLOCATABLE :: rwork(:)
  REAL, ALLOCATABLE :: rwork_sy(:)
  COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  COMPLEX, ALLOCATABLE :: u(:,:), vt(:,:)
  REAL, ALLOCATABLE :: s(:)
  COMPLEX, ALLOCATABLE :: resid(:,:)
  COMPLEX, ALLOCATABLE :: w(:,:), bbar(:,:), tmp(:,:)

  EXTERNAL :: CGELSY, CGESVD, CGEMM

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

  ! Run primal via CGELSY
  CALL CGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, wq, -1, rwork_sy, info)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  lwk_sy = MAX(1, INT(REAL(wq(1))))
  ALLOCATE(work(lwk_sy), rwork_sy(2*n))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL CGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwk_sy, rwork_sy, info)
  DEALLOCATE(work, rwork_sy)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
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
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF

  ! Compute SVD of A_orig for the derivative formula
  ALLOCATE(u(m, k), vt(k, n), s(k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL CGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, wq, -1, rwork_q, info_sv)
  lwk = MAX(1, INT(REAL(wq(1))))
  ALLOCATE(work(lwk), rwork(5*k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL CGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, work, lwk, rwork, info_sv)
  DEALLOCATE(work, rwork)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt, s)
    RETURN
  END IF

  ! Compute residual: resid = B_orig - A_orig * X
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), a_save, lda, b, ldb, (1.0e0, 0.0e0), resid, m)

  DEALLOCATE(b_save)

  ! W = V_r * S_r^{-2} * V_r^T * X_bar
  ALLOCATE(w(n, nrhs), tmp(r, nrhs))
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

  DEALLOCATE(a_save, resid, u, vt, s, w, bbar)

END SUBROUTINE CGELSY_B
