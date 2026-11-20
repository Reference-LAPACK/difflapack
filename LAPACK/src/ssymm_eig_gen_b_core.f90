! Single-precision generalized symmetric eigen reverse core (itype = 1, Z^T B Z = I).

SUBROUTINE SSYMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb_b, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda, ldb_b
  CHARACTER, INTENT(IN) :: uplo
  REAL, INTENT(IN) :: w(*), wd(*)
  REAL, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  REAL, INTENT(OUT) :: ad(lda, *), bd(ldb_b, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: LSAME

  REAL, ALLOCATABLE :: abar(:, :), bbar(:, :)
  REAL :: eps_scale, denom, beta, gamma
  INTEGER :: i, j, k, l

  info = 0
  IF (n < 1) RETURN

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = 0.0E0
      bd(i, j) = 0.0E0
    END DO
  END DO

  ALLOCATE(abar(n, n), bbar(n, n))
  abar = 0.0E0
  bbar = 0.0E0
  eps_scale = 10.0E0 * EPSILON(1.0E0)

  DO i = 1, n
    DO k = 1, n
      DO l = 1, n
        abar(k, l) = abar(k, l) + wd(i) * z(k, i) * z(l, i)
        bbar(k, l) = bbar(k, l) - wd(i) * w(i) * z(k, i) * z(l, i)
      END DO
    END DO
  END DO

  DO i = 1, n
    DO j = 1, n
      IF (i == j) CYCLE
      denom = w(j) - w(i)
      IF (ABS(denom) <= eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) CYCLE
      beta = 0.0E0
      DO k = 1, n
        beta = beta + z(k, i) * zd(k, j)
      END DO
      beta = beta / denom
      DO k = 1, n
        DO l = 1, n
          abar(k, l) = abar(k, l) + beta * z(k, j) * z(l, i)
          bbar(k, l) = bbar(k, l) - beta * w(j) * z(k, j) * z(l, i)
        END DO
      END DO
    END DO
  END DO

  DO i = 1, n
    gamma = 0.0E0
    DO k = 1, n
      gamma = gamma + zd(k, i) * z(k, i)
    END DO
    gamma = -0.5E0 * gamma
    DO k = 1, n
      DO l = 1, n
        bbar(k, l) = bbar(k, l) + gamma * z(k, i) * z(l, i)
      END DO
    END DO
  END DO

  DO j = 1, n
    DO i = j + 1, n
      abar(i, j) = 0.5E0 * (abar(i, j) + abar(j, i))
      abar(j, i) = abar(i, j)
      bbar(i, j) = 0.5E0 * (bbar(i, j) + bbar(j, i))
      bbar(j, i) = bbar(i, j)
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * abar(i, j)
          bd(i, j) = 2.0E0 * bbar(i, j)
        ELSE
          ad(i, j) = abar(i, j)
          bd(i, j) = bbar(i, j)
        END IF
      END DO
      DO i = 1, j - 1
        ad(i, j) = 0.0E0
        bd(i, j) = 0.0E0
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, j
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * abar(i, j)
          bd(i, j) = 2.0E0 * bbar(i, j)
        ELSE
          ad(i, j) = abar(i, j)
          bd(i, j) = bbar(i, j)
        END IF
      END DO
      DO i = j + 1, n
        ad(i, j) = 0.0E0
        bd(i, j) = 0.0E0
      END DO
    END DO
  END IF

  DEALLOCATE(abar, bbar)
END SUBROUTINE SSYMM_EIG_GEN_REVERSE_CORE
