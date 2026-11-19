!  CGELSY_D: Forward-mode tangent for CGELSY (pivoted QR least squares).
!
!  Uses CGELSY for primal (X, JPVT, RANK), then CGESVD for the
!  derivative via implicit differentiation of the pseudoinverse:
!    dX = V_r * S_r^{-2} * V_r^T * [A^T(dB - dA X) + dA^T r]
!  where r = B_orig - A_orig X is the LS residual.
!
!  On exit: B(1:n,:) = X, BD(1:n,:) = dX, JPVT and RANK set by CGELSY.
!
!  =====================================================================
SUBROUTINE CGELSY_D(m, n, nrhs, a, ad, lda, b, bd, ldb, jpvt, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  REAL, INTENT(IN) :: rcond
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)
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
  COMPLEX, ALLOCATABLE :: rhs(:,:), tmp(:,:)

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
    DO j = 1, nrhs
      DO i = 1, MAX(m, n)
        bd(i, j) = 0.0e0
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

  ! Compute RHS = A_orig^T * (dB - dA * X) + dA^T * resid
  ! First: bd = dB - dA * X  (bd already contains dB)
  CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), ad, lda, b, ldb, (1.0e0, 0.0e0), bd, ldb)

  ALLOCATE(rhs(n, nrhs))
  CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), a_save, lda, bd, ldb, (0.0e0, 0.0e0), rhs, n)
  CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), ad, lda, resid, m, (1.0e0, 0.0e0), rhs, n)

  DEALLOCATE(a_save, resid)

  ! Solve dX = V_r * S_r^{-2} * V_r^T * rhs
  ALLOCATE(tmp(r, nrhs))
  CALL CGEMM('N', 'N', r, nrhs, n, (1.0e0, 0.0e0), vt, k, rhs, n, (0.0e0, 0.0e0), tmp, r)
  DEALLOCATE(rhs)

  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO

  CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, tmp, r, (0.0e0, 0.0e0), bd, ldb)
  DEALLOCATE(tmp)

  ! Zero out BD(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0e0
      bd(i, j) = 0.0e0
    END DO
  END DO

  DEALLOCATE(u, vt, s)

END SUBROUTINE CGELSY_D
