!  DGELSD_D: Forward-mode tangent for DGELSD (SVD-based least squares).
!
!  Computes X = A^+ B via SVD, with tangent dX.
!  Runs DGESDD internally for the primal (U, S, VT), determines rank,
!  then computes dX via implicit differentiation of the pseudoinverse:
!    dX = V_r * S_r^{-2} * V_r^T * [A^T(dB - dA X) + dA^T r]
!  where r = B_orig - A_orig X is the LS residual.
!  dS comes from the SVD tangent: dS(i) = u_i^T dA v_i.
!
!  On exit: B(1:n,:) = X, BD(1:n,:) = dX, S = singular values,
!  SD = dS, RANK = effective rank.
!
!  =====================================================================
SUBROUTINE DGELSD_D(m, n, nrhs, a, ad, lda, b, bd, ldb, s, sd, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*), sd(*)

  INTEGER :: k, r, i, j, lwk, info_sv
  DOUBLE PRECISION :: rcond_use, smin, wq(1)
  INTEGER :: iwork_q(1)
  INTEGER, ALLOCATABLE :: iwork_svd(:)
  DOUBLE PRECISION, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: u(:,:), vt(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: c(:,:), d(:,:), resid(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: rhs(:,:), tmp(:,:)

  EXTERNAL :: DGESDD, DGEMM, DGEMV, DLAMCH, DDOT
  DOUBLE PRECISION :: DLAMCH, DDOT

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

  ! Run primal SVD: A = U * S * VT
  ALLOCATE(u(m, k), vt(k, n))
  CALL DGESDD('S', m, n, a(1,1), lda, s, u, m, vt, k, wq, -1, iwork_q, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF
  lwk = MAX(1, INT(wq(1)))
  ALLOCATE(work(lwk), iwork_svd(8*k))

  ! DGESDD destroys A, so use a_save copy
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL DGESDD('S', m, n, a, lda, s, u, m, vt, k, work, lwk, iwork_svd, info_sv)
  DEALLOCATE(work, iwork_svd)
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
        bd(i, j) = 0.0d0
      END DO
    END DO
    sd(1:k) = 0.0d0
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Compute dS: dS(i) = u_i^T * dA * v_i
  DO i = 1, k
    ALLOCATE(tmp(n, 1))
    CALL DGEMV('T', m, n, 1.0d0, ad, lda, u(1,i), 1, 0.0d0, tmp, 1)
    sd(i) = DDOT(n, tmp, 1, vt(i,1), k)
    DEALLOCATE(tmp)
  END DO

  ! Compute primal X = V_r * S_r^{-1} * U_r^T * B
  ALLOCATE(c(r, nrhs), d(r, nrhs))
  CALL DGEMM('T', 'N', r, nrhs, m, 1.0d0, u, m, b_save, ldb, 0.0d0, c, r)
  DO j = 1, nrhs
    DO i = 1, r
      d(i, j) = c(i, j) / s(i)
    END DO
  END DO
  CALL DGEMM('T', 'N', n, nrhs, r, 1.0d0, vt, k, d, r, 0.0d0, b, ldb)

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
  ! rhs = A_orig^T * bd
  CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, a_save, lda, bd, ldb, 0.0d0, rhs, n)
  ! rhs += dA^T * resid
  CALL DGEMM('T', 'N', n, nrhs, m, 1.0d0, ad, lda, resid, m, 1.0d0, rhs, n)

  DEALLOCATE(a_save, resid)

  ! Solve dX = V_r * S_r^{-2} * V_r^T * rhs
  ! Step 1: tmp = V_r^T * rhs  (r x nrhs)
  ALLOCATE(tmp(r, nrhs))
  CALL DGEMM('N', 'N', r, nrhs, n, 1.0d0, vt, k, rhs, n, 0.0d0, tmp, r)
  DEALLOCATE(rhs)

  ! Step 2: tmp(i,:) /= S(i)^2
  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO

  ! Step 3: dX = V_r^T^T * tmp = VT(1:r,:)^T * tmp
  CALL DGEMM('T', 'N', n, nrhs, r, 1.0d0, vt, k, tmp, r, 0.0d0, bd, ldb)
  DEALLOCATE(tmp)

  ! Zero out B(n+1:m,:) and BD(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
      bd(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(u, vt, c, d)

END SUBROUTINE DGELSD_D
