!  ZHEGVX_D: Forward-mode differentiated ZHEGVX (expert generalized symmetric eigenvalue)
!
!  Solves generalized symmetric eigenvalue problem: A*x = λ*B*x
!  where A and B are symmetric, and B is positive definite.
!  Expert version with range selection.
!
!  Derivative formula (for distinct eigenvalues):
!    dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
!    where v_i are eigenvectors
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -300: Near-defective matrix detected (|v_i^T * B * v_i| < tol)
!    INFO = -301: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE ZHEGVX_D(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
                    vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, lrwork, n, il, iu
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*), ifail(*)

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0d0, 0.0d0)
  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0)
  DOUBLE PRECISION, PARAMETER :: SZERO = 0.0d0
  DOUBLE PRECISION, PARAMETER :: SONE = 1.0d0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0d-5
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0d-6

  ! Local Scalars
  INTEGER :: i, j, k, lwmin
  DOUBLE PRECISION :: lambda_i, vBv_mag, diff_mag
  COMPLEX*16 :: v_dA_v, v_dB_v, numer_cmplx
  DOUBLE PRECISION :: numer_real, denom
  LOGICAL :: compute_z

  ! Local Arrays
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)  ! Save original B (routine modifies it)

  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHEGVX, ZGEMM, ZHADAMARD, ZLACPY

  ! This implementation currently supports only ITYPE=1.
  IF (ITYPE /= 1) THEN
    INFO = -1
    M = 0
    RETURN
  END IF

  ! Derivatives require eigenvectors.
  IF (.NOT. LSAME(jobz, 'V')) THEN
    INFO = -2
    M = 0
    RETURN
  END IF

  compute_z = LSAME(jobz, 'V')
  
  ! Initialize INFO to 0
  INFO = 0

  LWMIN = MAX(1, 2 * N)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -25
    M = 0
    RETURN
  END IF
  
  ! Save original B matrix (routine modifies it)
  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, B, LDB, B_orig, N)

  ! Call ZHEGVX to get eigenvalues and eigenvectors
  CALL ZHEGVX(itype, jobz, range, uplo, N, A, LDA, B, LDB, VL, VU, IL, IU, &
              ABSTOL, M, W, Z, LDZ, WORK, LWORK, RWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(B_orig)
    RETURN
  END IF

  ! Check for repeated eigenvalues
  DO i = 1, M
    DO j = i+1, M
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(B_orig)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, M), dB_v(N, M), B_v(N, M))
  ALLOCATE(vBv_vec(M))
  IF (compute_z) THEN
    ALLOCATE(Fmat(M, M))
  END IF

  ! Initialize derivatives to zero
  DO i = 1, M
    WD(i) = SZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z (only M columns)
  IF (compute_z) THEN
    BLOCK
      COMPLEX*16, ALLOCATABLE :: AD_full(:, :), BD_full(:, :), B_full(:, :)
      ALLOCATE(AD_full(N, N), BD_full(N, N), B_full(N, N))
      CALL ZHEGVX_D_HERM_FROM_UPLO(N, UPLO, AD, LDA, AD_full, N)
      CALL ZHEGVX_D_HERM_FROM_UPLO(N, UPLO, BD, LDB, BD_full, N)
      CALL ZHEGVX_D_HERM_FROM_UPLO(N, UPLO, B_orig, N, B_full, N)

      CALL ZGEMM('N', 'N', N, M, N, CONE, AD_full, N, Z, LDZ, CZERO, dA_v, N)
      CALL ZGEMM('N', 'N', N, M, N, CONE, BD_full, N, Z, LDZ, CZERO, dB_v, N)
      CALL ZGEMM('N', 'N', N, M, N, CONE, B_full, N, Z, LDZ, CZERO, B_v, N)

      DEALLOCATE(AD_full, BD_full, B_full)
    END BLOCK
  END IF

  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = SZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + REAL(CONJG(Z(k, i)) * B_v(k, i))
      END DO
      ! Check for near-defective case
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)
        IF (compute_z) DEALLOCATE(Fmat)
        RETURN
      END IF
    END DO

    ! Compute eigenvalue derivatives
    DO i = 1, M
      lambda_i = W(i)
      
      ! v_i^T * dA * v_i
      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + CONJG(Z(k, i)) * dA_v(k, i)
      END DO
      
      ! v_i^T * dB * v_i
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + CONJG(Z(k, i)) * dB_v(k, i)
      END DO
      
      ! dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
      numer_cmplx = v_dA_v - lambda_i * v_dB_v
      denom = vBv_vec(i)
      WD(i) = REAL(numer_cmplx) / denom
    END DO
  ELSE
    ! Eigenvalues only - set derivatives to zero
    DO i = 1, M
      WD(i) = SZERO
    END DO
  END IF

  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = CZERO
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = SONE / (W(j) - W(i))
        END IF
      END DO
    END DO

    ! Compute eigenvector derivatives
    DO i = 1, M
      lambda_i = W(i)
      DO j = 1, M
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer_cmplx = CZERO
          DO k = 1, N
            numer_cmplx = numer_cmplx + CONJG(Z(k, j)) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          
          ! Coefficient for v_j
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer_cmplx = numer_cmplx / denom
            ! Add contribution: F(i,j) * numer_cmplx * v_j
            DO k = 1, N
              ZD(k, i) = ZD(k, i) + Fmat(i, j) * numer_cmplx * Z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)

END SUBROUTINE ZHEGVX_D

SUBROUTINE ZHEGVX_D_HERM_FROM_UPLO(N, UPLO, APACK, LDAP, AFULL, LDAFULL)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N, LDAP, LDAFULL
  CHARACTER, INTENT(IN) :: UPLO
  COMPLEX*16, INTENT(IN) :: APACK(LDAP, *)
  COMPLEX*16, INTENT(OUT) :: AFULL(LDAFULL, *)
  INTEGER :: I, J

  DO J = 1, N
    DO I = 1, N
      AFULL(I, J) = (0.0d0, 0.0d0)
    END DO
  END DO

  IF (UPLO == 'L' .OR. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = CONJG(APACK(I, J))
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = CONJG(APACK(I, J))
      END DO
    END DO
  END IF
END SUBROUTINE ZHEGVX_D_HERM_FROM_UPLO

