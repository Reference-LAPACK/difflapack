! Reverse-mode adjoint for generalized Hermitian eigenproblem (itype = 1):
!   A Z = B Z diag(w),  Z^H B Z = I.  Cotangents (wd, zd) -> Hermitian (ad, bd) in UPLO layout.

SUBROUTINE ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb_b, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda, ldb_b
  CHARACTER, INTENT(IN) :: uplo
  DOUBLE PRECISION, INTENT(IN) :: w(*), wd(*)
  COMPLEX*16, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *), bd(ldb_b, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: LSAME

  COMPLEX*16, ALLOCATABLE :: abar(:, :), bbar(:, :)
  DOUBLE PRECISION :: eps_scale, denom, gamma
  COMPLEX*16 :: beta
  INTEGER :: i, j, k, l

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)

  info = 0
  IF (n < 1) RETURN

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = CZERO
      bd(i, j) = CZERO
    END DO
  END DO

  ALLOCATE(abar(n, n), bbar(n, n))
  abar = CZERO
  bbar = CZERO
  eps_scale = 10.0D0 * EPSILON(1.0D0)

  DO i = 1, n
    DO k = 1, n
      DO l = 1, n
        abar(k, l) = abar(k, l) + DCMPLX(wd(i), 0.0D0) * z(k, i) * DCONJG(z(l, i))
        bbar(k, l) = bbar(k, l) - DCMPLX(wd(i) * w(i), 0.0D0) * z(k, i) * DCONJG(z(l, i))
      END DO
    END DO
  END DO

  DO i = 1, n
    DO j = 1, n
      IF (i == j) CYCLE
      denom = w(j) - w(i)
      IF (ABS(denom) <= eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0D0)) CYCLE
      beta = CZERO
      DO k = 1, n
        beta = beta + DCONJG(zd(k, i)) * z(k, j)
      END DO
      beta = beta / DCMPLX(denom, 0.0D0)
      DO k = 1, n
        DO l = 1, n
          abar(k, l) = abar(k, l) + beta * z(k, j) * DCONJG(z(l, i))
          bbar(k, l) = bbar(k, l) - beta * DCMPLX(w(i), 0.0D0) * z(k, j) * DCONJG(z(l, i))
        END DO
      END DO
    END DO
  END DO

  DO i = 1, n
    gamma = 0.0D0
    DO k = 1, n
      gamma = gamma + DBLE(DCONJG(zd(k, i)) * z(k, i))
    END DO
    gamma = -0.5D0 * gamma
    DO k = 1, n
      DO l = 1, n
        bbar(k, l) = bbar(k, l) + DCMPLX(gamma, 0.0D0) * z(k, i) * DCONJG(z(l, i))
      END DO
    END DO
  END DO

  DO j = 1, n
    DO i = 1, n
      abar(i, j) = 0.5D0 * (abar(i, j) + DCONJG(abar(j, i)))
      bbar(i, j) = 0.5D0 * (bbar(i, j) + DCONJG(bbar(j, i)))
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0D0 * abar(i, j)
          bd(i, j) = 2.0D0 * bbar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(abar(i, j)), 0.0D0)
          bd(i, j) = DCMPLX(DBLE(bbar(i, j)), 0.0D0)
        END IF
      END DO
      DO i = 1, j - 1
        ad(i, j) = CZERO
        bd(i, j) = CZERO
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, j
        IF (i /= j) THEN
          ad(i, j) = 2.0D0 * abar(i, j)
          bd(i, j) = 2.0D0 * bbar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(abar(i, j)), 0.0D0)
          bd(i, j) = DCMPLX(DBLE(bbar(i, j)), 0.0D0)
        END IF
      END DO
      DO i = j + 1, n
        ad(i, j) = CZERO
        bd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(abar, bbar)
END SUBROUTINE ZHEMM_EIG_GEN_REVERSE_CORE
