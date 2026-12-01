!  CGELSD_D: Forward-mode tangent for CGELSD (SVD-based least squares).
!
!  Computes X = A^+ B via SVD, with tangent dX.
!  Runs CGESDD internally for the primal (U, S, VT), determines rank,
!  then computes dX via implicit differentiation of the pseudoinverse:
!    dX = V_r * S_r^{-2} * V_r^T * [A^T(dB - dA X) + dA^T r]
!  where r = B_orig - A_orig X is the LS residual.
!  dS comes from the SVD tangent: dS(i) = u_i^T dA v_i.
!
!  On exit: B(1:n,:) = X, BD(1:n,:) = dX, S = singular values,
!  SD = dS, RANK = effective rank.
!
!  =====================================================================
SUBROUTINE CGELSD_D(m, n, nrhs, a, ad, lda, b, bd, ldb, s, sd, rcond, rank, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: rank, info
  REAL, INTENT(IN) :: rcond
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(INOUT) :: bd(ldb, *)
  REAL, INTENT(OUT) :: s(*), sd(*)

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
  COMPLEX, ALLOCATABLE :: rhs(:,:), tmp(:,:)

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

  ! Run primal SVD: A = U * S * VT
  ALLOCATE(u(m, k), vt(k, n))
  CALL CGESDD('S', m, n, a(1,1), lda, s, u, m, vt, k, wq, -1, rwork_q, iwork_q, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF
  lwk = MAX(1, INT(REAL(wq(1))))
  ALLOCATE(work(lwk))
  ALLOCATE(rwork(5*k*k + 7*k), iwork_svd(8*k))

  ! CGESDD destroys A, so use a_save copy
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
        bd(i, j) = 0.0e0
      END DO
    END DO
    sd(1:k) = 0.0e0
    DEALLOCATE(a_save, b_save, u, vt)
    RETURN
  END IF

  ! Compute dS: dS(i) = u_i^T * dA * v_i
  DO i = 1, k
    ALLOCATE(tmp(n, 1))
    CALL CGEMV('C', m, n, (1.0e0, 0.0e0), ad, lda, u(1,i), 1, (0.0e0, 0.0e0), tmp, 1)
    sd(i) = 0.0e0
    DO j = 1, n
      sd(i) = sd(i) + REAL(CONJG(tmp(j,1)) * CONJG(vt(i, j)))
    END DO
    DEALLOCATE(tmp)
  END DO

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

  DEALLOCATE(b_save)

  ! Compute RHS = A_orig^T * (dB - dA * X) + dA^T * resid
  ! First: bd = dB - dA * X  (bd already contains dB)
  CALL CGEMM('N', 'N', m, nrhs, n, (-1.0e0, 0.0e0), ad, lda, b, ldb, (1.0e0, 0.0e0), bd, ldb)

  ALLOCATE(rhs(n, nrhs))
  ! rhs = A_orig^T * bd
  CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), a_save, lda, bd, ldb, (0.0e0, 0.0e0), rhs, n)
  ! rhs += dA^T * resid
  CALL CGEMM('C', 'N', n, nrhs, m, (1.0e0, 0.0e0), ad, lda, resid, m, (1.0e0, 0.0e0), rhs, n)

  DEALLOCATE(a_save, resid)

  ! Solve dX = V_r * S_r^{-2} * V_r^T * rhs
  ! Step 1: tmp = V_r^T * rhs  (r x nrhs)
  ALLOCATE(tmp(r, nrhs))
  CALL CGEMM('N', 'N', r, nrhs, n, (1.0e0, 0.0e0), vt, k, rhs, n, (0.0e0, 0.0e0), tmp, r)
  DEALLOCATE(rhs)

  ! Step 2: tmp(i,:) /= S(i)^2
  DO j = 1, nrhs
    DO i = 1, r
      tmp(i, j) = tmp(i, j) / (s(i) * s(i))
    END DO
  END DO

  ! Step 3: dX = V_r^T^T * tmp = VT(1:r,:)^T * tmp
  CALL CGEMM('C', 'N', n, nrhs, r, (1.0e0, 0.0e0), vt, k, tmp, r, (0.0e0, 0.0e0), bd, ldb)
  DEALLOCATE(tmp)

  ! Zero out B(n+1:m,:) and BD(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0e0
      bd(i, j) = 0.0e0
    END DO
  END DO

  DEALLOCATE(u, vt, c, d)

END SUBROUTINE CGELSD_D
