!  DGELSY_B: Reverse-mode adjoint for DGELSY (pivoted QR least squares).
!
!  Uses DGELSY for primal (X, JPVT, RANK), then DGESVD for the
!  derivative via implicit differentiation of the pseudoinverse:
!    W  = V_r * S_r^{-2} * V_r^T * X_bar
!    B_bar = A_orig * W
!    A_bar = -B_bar * X^T + resid * W^T
!
!  On entry BDB(1:n,:) = X_bar; on exit BDB = B_bar.
!  ADB is overwritten with A_bar.
!
!  =====================================================================
SUBROUTINE DGELSY_B(m, n, nrhs, a, adb, lda, b, bdb, ldb, jpvt, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bdb(ldb, *)
  INTEGER, INTENT(INOUT) :: jpvt(*)

  INTEGER :: k, r, i, j, lwk, lwk_sy, info_sv
  DOUBLE PRECISION :: wq(1)
  DOUBLE PRECISION, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: u(:,:), vt(:,:), s(:)
  DOUBLE PRECISION, ALLOCATABLE :: resid(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: w(:,:), bbar(:,:), tmp(:,:)

  EXTERNAL :: DGELSY, DGESVD, DGEMM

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

  ! Run primal via DGELSY
  CALL DGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, wq, -1, info)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  lwk_sy = MAX(1, INT(wq(1)))
  ALLOCATE(work(lwk_sy))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwk_sy, info)
  DEALLOCATE(work)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  r = rank

  IF (r == 0) THEN
    DO j = 1, n
      DO i = 1, m
        adb(i, j) = 0.0d0
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bdb(i, j) = 0.0d0
        b(i, j) = 0.0d0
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
  CALL DGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, wq, -1, info_sv)
  lwk = MAX(1, INT(wq(1)))
  ALLOCATE(work(lwk))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGESVD('S', 'S', m, n, a, lda, s, u, m, vt, k, work, lwk, info_sv)
  DEALLOCATE(work)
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
  CALL DGEMM('N', 'N', m, nrhs, n, -1.0d0, a_save, lda, b, ldb, 1.0d0, resid, m)

  DEALLOCATE(b_save)

  ! W = V_r * S_r^{-2} * V_r^T * X_bar
  ALLOCATE(w(n, nrhs), tmp(r, nrhs))
  CALL DGEMM('N', 'N', r, nrhs, n, 1.0d0, vt, k, bdb, ldb, 0.0d0, tmp, r)
  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO
  CALL DGEMM('T', 'N', n, nrhs, r, 1.0d0, vt, k, tmp, r, 0.0d0, w, n)
  DEALLOCATE(tmp)

  ! B_bar = A_orig * W
  ALLOCATE(bbar(m, nrhs))
  CALL DGEMM('N', 'N', m, nrhs, n, 1.0d0, a_save, lda, w, n, 0.0d0, bbar, m)

  ! A_bar = -B_bar * X^T + resid * W^T
  CALL DGEMM('N', 'T', m, n, nrhs, -1.0d0, bbar, m, b, ldb, 0.0d0, adb, lda)
  CALL DGEMM('N', 'T', m, n, nrhs, 1.0d0, resid, m, w, n, 1.0d0, adb, lda)

  ! Copy B_bar to output
  DO j = 1, nrhs
    DO i = 1, m
      bdb(i, j) = bbar(i, j)
    END DO
  END DO

  ! Zero X in B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(a_save, resid, u, vt, s, w, bbar)

END SUBROUTINE DGELSY_B
