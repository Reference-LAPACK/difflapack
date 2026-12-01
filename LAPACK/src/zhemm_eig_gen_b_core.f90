! Reverse-mode adjoint for generalized Hermitian eigenproblem (itype = 1):
!   A Z = B Z diag(w),  Z^H B Z = I.  Cotangents (wd, zd) -> Hermitian (ad, bd) in UPLO layout.
!
! Uses ZGEMM-based Giles formula:
!   S(i,j) = (Z^H Zd)(i,j) / (w(j)-w(i)) for i/=j,  S(i,i) = wd(i)
!   Abar = Hermitianize( Z S Z^H )
!   Bbar = Hermitianize( -Z diag(w) S Z^H - 0.5 Z diag(gamma) Z^H )
!   gamma(i) = Re( z_i^H zd_i )

SUBROUTINE ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb_b, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda, ldb_b
  CHARACTER, INTENT(IN) :: uplo
  DOUBLE PRECISION, INTENT(IN) :: w(*), wd(*)
  COMPLEX*16, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *), bd(ldb_b, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: LSAME, ZGEMM

  COMPLEX*16, ALLOCATABLE :: VhZd(:,:), S(:,:), WS(:,:)
  COMPLEX*16, ALLOCATABLE :: temp(:,:), G_A(:,:), G_B(:,:)
  COMPLEX*16, ALLOCATABLE :: Abar(:,:), Bbar(:,:)
  DOUBLE PRECISION :: eps_scale, denom
  INTEGER :: i, j

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0), CONE = (1.0D0, 0.0D0)

  info = 0
  IF (n < 1) RETURN

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = CZERO
      bd(i, j) = CZERO
    END DO
  END DO

  ALLOCATE(VhZd(n, n), S(n, n), WS(n, n))
  ALLOCATE(temp(n, n), G_A(n, n), G_B(n, n))
  ALLOCATE(Abar(n, n), Bbar(n, n))

  eps_scale = 10.0D0 * EPSILON(1.0D0)

  CALL ZGEMM('C', 'N', n, n, n, CONE, z, ldz, zd, ldz, CZERO, VhZd, n)

  S = CZERO
  DO i = 1, n
    DO j = 1, n
      IF (i /= j) THEN
        denom = w(j) - w(i)
        IF (ABS(denom) > eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0D0)) THEN
          S(i, j) = VhZd(i, j) / DCMPLX(denom, 0.0D0)
        END IF
      END IF
    END DO
    S(i, i) = DCMPLX(wd(i), 0.0D0)
  END DO

  ! G_A = Z * S * Z^H  (for Abar)
  CALL ZGEMM('N', 'N', n, n, n, CONE, z, ldz, S, n, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, n, CONE, temp, n, z, ldz, CZERO, G_A, n)

  ! WS(i,j) = S(i,j) * w(j)  (= S * diag(w), for Bbar)
  DO j = 1, n
    DO i = 1, n
      WS(i, j) = S(i, j) * DCMPLX(w(j), 0.0D0)
    END DO
  END DO

  ! G_B = -Z * WS * Z^H - 0.5 * Z * diag(gamma) * Z^H
  !      = -Z * (WS + 0.5*diag(gamma)) * Z^H
  ! gamma(i) = Re(VhZd(i,i)) = Re(z_i^H zd_i)
  DO i = 1, n
    WS(i, i) = WS(i, i) + DCMPLX(0.5D0 * DBLE(VhZd(i, i)), 0.0D0)
  END DO

  CALL ZGEMM('N', 'N', n, n, n, CONE, z, ldz, WS, n, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, n, -CONE, temp, n, z, ldz, CZERO, G_B, n)

  ! Hermitianize
  DO j = 1, n
    DO i = 1, n
      Abar(i, j) = 0.5D0 * (G_A(i, j) + DCONJG(G_A(j, i)))
      Bbar(i, j) = 0.5D0 * (G_B(i, j) + DCONJG(G_B(j, i)))
    END DO
  END DO

  ! Extract triangle into output
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0D0 * Abar(i, j)
          bd(i, j) = 2.0D0 * Bbar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(Abar(i, j)), 0.0D0)
          bd(i, j) = DCMPLX(DBLE(Bbar(i, j)), 0.0D0)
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
          ad(i, j) = 2.0D0 * Abar(i, j)
          bd(i, j) = 2.0D0 * Bbar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(Abar(i, j)), 0.0D0)
          bd(i, j) = DCMPLX(DBLE(Bbar(i, j)), 0.0D0)
        END IF
      END DO
      DO i = j + 1, n
        ad(i, j) = CZERO
        bd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(VhZd, S, WS, temp, G_A, G_B, Abar, Bbar)
END SUBROUTINE ZHEMM_EIG_GEN_REVERSE_CORE
