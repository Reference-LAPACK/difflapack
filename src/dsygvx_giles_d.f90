!  DSYGVX_D: Forward-mode differentiated DSYGVX (expert generalized symmetric eigenvalue)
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
SUBROUTINE DSYGVX_D(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, &
                    vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                    work, workd, lwork, iwork, ifail, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n, il, iu
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*), ifail(*)

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k, lwmin
  DOUBLE PRECISION :: lambda_i, vBv, v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z

  ! Local Arrays
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)

  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSYGVX, DGEMM, DHADAMARD, DLACPY
  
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

  LWMIN = MAX(1, 8 * N)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -25
    M = 0
    RETURN
  END IF
  
  ! Save original B matrix (routine modifies it)
  ALLOCATE(B_orig(N, N))
  CALL DLACPY('A', N, N, B, LDB, B_orig, N)

  ! Call DSYGVX to get eigenvalues and eigenvectors
  CALL DSYGVX(itype, jobz, range, uplo, N, A, LDA, B, LDB, VL, VU, IL, IU, &
              ABSTOL, M, W, Z, LDZ, WORK, LWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0) RETURN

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
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = DZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z (only M columns)
  IF (compute_z) THEN
    ! AD/BD and the saved B_orig are in UPLO storage; build full symmetric
    ! matrices before applying derivative algebra.
    BLOCK
      DOUBLE PRECISION, ALLOCATABLE :: AD_full(:, :), BD_full(:, :), B_full(:, :)
      ALLOCATE(AD_full(N, N), BD_full(N, N), B_full(N, N))
      CALL DSYGVX_SYM_FROM_UPLO(N, UPLO, AD, LDA, AD_full, N)
      CALL DSYGVX_SYM_FROM_UPLO(N, UPLO, BD, LDB, BD_full, N)
      CALL DSYGVX_SYM_FROM_UPLO(N, UPLO, B_orig, N, B_full, N)

      CALL DGEMM('N', 'N', N, M, N, DONE, AD_full, N, Z, LDZ, DZERO, dA_v, N)
      CALL DGEMM('N', 'N', N, M, N, DONE, BD_full, N, Z, LDZ, DZERO, dB_v, N)
      CALL DGEMM('N', 'N', N, M, N, DONE, B_full, N, Z, LDZ, DZERO, B_v, N)

      DEALLOCATE(AD_full, BD_full, B_full)
    END BLOCK
  END IF

  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + Z(k, i) * B_v(k, i)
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
      v_dA_v = DZERO
      DO k = 1, N
        v_dA_v = v_dA_v + Z(k, i) * dA_v(k, i)
      END DO
      
      ! v_i^T * dB * v_i
      v_dB_v = DZERO
      DO k = 1, N
        v_dB_v = v_dB_v + Z(k, i) * dB_v(k, i)
      END DO
      
      ! dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
      numer = v_dA_v - lambda_i * v_dB_v
      denom = vBv_vec(i)
      WD(i) = numer / denom
    END DO
  ELSE
    ! Eigenvalues only - set derivatives to zero
    WD(1:M) = DZERO
  END IF

  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = DZERO
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = DONE / (W(j) - W(i))
        END IF
      END DO
    END DO

    ! Compute eigenvector derivatives
    DO i = 1, M
      lambda_i = W(i)
      DO j = 1, M
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer = DZERO
          DO k = 1, N
            numer = numer + Z(k, j) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          
          ! Coefficient for v_j
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / denom
            ! Add contribution: F(i,j) * numer * v_j
            DO k = 1, N
              ZD(k, i) = ZD(k, i) + Fmat(i, j) * numer * Z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)

END SUBROUTINE DSYGVX_D


SUBROUTINE DSYGVX_SYM_FROM_UPLO(N, UPLO, APACK, LDAP, AFULL, LDAFULL)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: N, LDAP, LDAFULL
  CHARACTER, INTENT(IN) :: UPLO
  DOUBLE PRECISION, INTENT(IN) :: APACK(LDAP, *)
  DOUBLE PRECISION, INTENT(OUT) :: AFULL(LDAFULL, *)
  INTEGER :: I, J

  DO J = 1, N
    DO I = 1, N
      AFULL(I, J) = 0.0D0
    END DO
  END DO

  IF (UPLO == 'L' .OR. UPLO == 'l') THEN
    DO J = 1, N
      DO I = J, N
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = APACK(I, J)
      END DO
    END DO
  ELSE
    DO J = 1, N
      DO I = 1, J
        AFULL(I, J) = APACK(I, J)
        AFULL(J, I) = APACK(I, J)
      END DO
    END DO
  END IF
END SUBROUTINE DSYGVX_SYM_FROM_UPLO

