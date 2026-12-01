!  DGELSY_D: Forward-mode tangent for DGELSY (pivoted QR least squares).
!
!  Uses DGELSY for primal (X, JPVT, RANK), then DGESVD for the
!  derivative via implicit differentiation of the pseudoinverse:
!    dX = V_r * S_r^{-2} * V_r^T * [A^T(dB - dA X) + dA^T r]
!  where r = B_orig - A_orig X is the LS residual.
!
!  On exit: B(1:n,:) = X, BD(1:n,:) = dX, JPVT and RANK set by DGELSY.
!
!  =====================================================================
SUBROUTINE DGELSY_D(m, n, nrhs, a, ad, lda, b, bd, ldb, jpvt, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)
  INTEGER, INTENT(INOUT) :: jpvt(*)

  INTEGER :: k, r, i, j, lwk, lwk_sy, info_sv
  DOUBLE PRECISION :: wq(1)
  DOUBLE PRECISION, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: u(:,:), vt(:,:), s(:)
  DOUBLE PRECISION, ALLOCATABLE :: resid(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: rhs(:,:), tmp(:,:)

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
    DO j = 1, nrhs
      DO i = 1, MAX(m, n)
        bd(i, j) = 0.0d0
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

  ! Compute RHS = A_orig^T * (dB - dA * X) + dA^T * resid
  ! First: bd = dB - dA * X  (bd already contains dB)
  CALL DGEMM('N', 'N', m, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)

  ALLOCATE(rhs(n, nrhs))
  CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, a_save, lda, bd, ldb, 0.0d0, rhs, n)
  CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, ad, lda, resid, m, 1.0d0, rhs, n)

  DEALLOCATE(a_save, resid)

  ! Solve dX = V_r * S_r^{-2} * V_r^T * rhs
  ALLOCATE(tmp(r, nrhs))
  CALL DGEMM('N', 'N', r, nrhs, n, 1.0d0, vt, k, rhs, n, 0.0d0, tmp, r)
  DEALLOCATE(rhs)

  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO

  CALL DGEMM('T', 'N', n, nrhs, r, 1.0d0, vt, k, tmp, r, 0.0d0, bd, ldb)
  DEALLOCATE(tmp)

  ! Zero out BD(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
      bd(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(u, vt, s)

END SUBROUTINE DGELSY_D
