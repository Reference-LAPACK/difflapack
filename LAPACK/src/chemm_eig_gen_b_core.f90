! Single-precision generalized Hermitian eigen reverse core (itype = 1).

SUBROUTINE CHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb_b, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda, ldb_b
  CHARACTER, INTENT(IN) :: uplo
  REAL, INTENT(IN) :: w(*), wd(*)
  COMPLEX, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  COMPLEX, INTENT(OUT) :: ad(lda, *), bd(ldb_b, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: LSAME

  COMPLEX, ALLOCATABLE :: abar(:, :), bbar(:, :)
  REAL :: eps_scale, denom, gamma
  COMPLEX :: beta
  INTEGER :: i, j, k, l

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)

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
  eps_scale = 10.0E0 * EPSILON(1.0E0)

  DO i = 1, n
    DO k = 1, n
      DO l = 1, n
        abar(k, l) = abar(k, l) + CMPLX(wd(i), 0.0E0) * z(k, i) * CONJG(z(l, i))
        bbar(k, l) = bbar(k, l) - CMPLX(wd(i) * w(i), 0.0E0) * z(k, i) * CONJG(z(l, i))
      END DO
    END DO
  END DO

  DO i = 1, n
    DO j = 1, n
      IF (i == j) CYCLE
      denom = w(j) - w(i)
      IF (ABS(denom) <= eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) CYCLE
      beta = CZERO
      DO k = 1, n
        beta = beta + CONJG(zd(k, i)) * z(k, j)
      END DO
      beta = beta / CMPLX(denom, 0.0E0)
      DO k = 1, n
        DO l = 1, n
          abar(k, l) = abar(k, l) + beta * z(k, j) * CONJG(z(l, i))
          bbar(k, l) = bbar(k, l) - beta * CMPLX(w(i), 0.0E0) * z(k, j) * CONJG(z(l, i))
        END DO
      END DO
    END DO
  END DO

  DO i = 1, n
    gamma = 0.0E0
    DO k = 1, n
      gamma = gamma + REAL(CONJG(zd(k, i)) * z(k, i))
    END DO
    gamma = -0.5E0 * gamma
    DO k = 1, n
      DO l = 1, n
        bbar(k, l) = bbar(k, l) + CMPLX(gamma, 0.0E0) * z(k, i) * CONJG(z(l, i))
      END DO
    END DO
  END DO

  DO j = 1, n
    DO i = 1, n
      abar(i, j) = 0.5E0 * (abar(i, j) + CONJG(abar(j, i)))
      bbar(i, j) = 0.5E0 * (bbar(i, j) + CONJG(bbar(j, i)))
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * abar(i, j)
          bd(i, j) = 2.0E0 * bbar(i, j)
        ELSE
          ad(i, j) = CMPLX(REAL(abar(i, j)), 0.0E0)
          bd(i, j) = CMPLX(REAL(bbar(i, j)), 0.0E0)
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
          ad(i, j) = 2.0E0 * abar(i, j)
          bd(i, j) = 2.0E0 * bbar(i, j)
        ELSE
          ad(i, j) = CMPLX(REAL(abar(i, j)), 0.0E0)
          bd(i, j) = CMPLX(REAL(bbar(i, j)), 0.0E0)
        END IF
      END DO
      DO i = j + 1, n
        ad(i, j) = CZERO
        bd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(abar, bbar)
END SUBROUTINE CHEMM_EIG_GEN_REVERSE_CORE
