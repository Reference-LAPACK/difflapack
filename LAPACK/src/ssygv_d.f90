!  SSYGV_D: Forward-mode differentiated SSYGV (generalized symmetric eigenvalue)
!
!  Solves generalized symmetric eigenvalue problem: A*x = λ*B*x
!  where A and B are symmetric, and B is positive definite.
!
!  Derivative formula (for distinct eigenvalues):
!    dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
!    where v_i are eigenvectors
!
!  For eigenvector derivatives, we use:
!    dv_i = Σ_{j≠i} [(v_j^T * (dA - λ_i*dB) * v_i) / ((λ_i - λ_j) * (v_j^T * B * v_j))] * v_j
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -300: Near-defective matrix detected (|v_i^T * B * v_i| < tol)
!    INFO = -301: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE SSYGV_D(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  REAL, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  
  REAL :: work(*), workd(*)

  ! Parameters
  REAL, PARAMETER :: SZERO = 0.0E0
  REAL, PARAMETER :: SONE = 1.0E0
  REAL, PARAMETER :: EIG_TOL = 1.0E-5
  REAL, PARAMETER :: DEF_TOL = 1.0E-6

  ! Local Scalars
  INTEGER :: i, j, k, lwmin
  REAL :: lambda_i, vBv, v_dA_v, v_dB_v, numer, denom
  REAL :: diff_mag
  LOGICAL :: compute_z

  ! Local Arrays
  REAL, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  REAL, ALLOCATABLE :: B_orig(:,:)  ! Save original B (SSYGV modifies it)
  REAL, ALLOCATABLE :: z(:,:), zd(:,:)  ! Copy of eigenvectors for computation

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: SSYGV, LSAME, SGEMM, SHADAMARD, SLACPY

  compute_z = LSAME(jobz, 'V')

  LWMIN = MAX(1, 3 * N - 1)
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -15
    RETURN
  END IF
  
  ! Allocate eigenvector arrays
  IF (compute_z) THEN
    ALLOCATE(z(N, N), zd(N, N))
  END IF
  
  ! Save original B matrix (routine modifies it)
  ALLOCATE(B_orig(N, N))
  CALL SLACPY('A', N, N, B, LDB, B_orig, N)

  ! Call SSYGV to get eigenvalues and eigenvectors
  ! On exit, A contains eigenvectors if JOBZ='V'
  CALL SSYGV(itype, jobz, uplo, N, A, LDA, B, LDB, W, WORK, LWORK, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(B_orig)
    IF (compute_z) DEALLOCATE(z, zd)
    RETURN
  END IF
  
  ! Copy eigenvectors from A to Z (A contains eigenvectors on exit)
  IF (compute_z) THEN
    CALL SLACPY('A', N, N, A, LDA, Z, N)
    ! Initialize zd
    zd = SZERO
  END IF

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(B_orig)
        IF (compute_z) DEALLOCATE(z, zd)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, N), dB_v(N, N), B_v(N, N))
  ALLOCATE(vBv_vec(N))
  IF (compute_z) THEN
    ALLOCATE(Fmat(N, N))
  END IF

  ! Initialize derivatives to zero
  DO i = 1, N
    WD(i) = SZERO
    IF (compute_z) THEN
      DO j = 1, N
        zd(j, i) = SZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL SGEMM('N', 'N', N, N, N, SONE, AD, LDA, Z, N, SZERO, dA_v, N)
    CALL SGEMM('N', 'N', N, N, N, SONE, BD, LDB, Z, N, SZERO, dB_v, N)
    ! Use original B matrix, not the modified one
    CALL SGEMM('N', 'N', N, N, N, SONE, B_orig, N, Z, N, SZERO, B_v, N)
  END IF

  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = SZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + Z(k, i) * B_v(k, i)
      END DO
      ! Check for near-defective case
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, z, zd)
        DEALLOCATE(Fmat)
        RETURN
      END IF
    END DO

    ! Compute eigenvalue derivatives
    DO i = 1, N
      lambda_i = W(i)
      
      ! v_i^T * dA * v_i
      v_dA_v = SZERO
      DO k = 1, N
        v_dA_v = v_dA_v + Z(k, i) * dA_v(k, i)
      END DO
      
      ! v_i^T * dB * v_i
      v_dB_v = SZERO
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
    DO i = 1, N
      WD(i) = SZERO
    END DO
  END IF

  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = SZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = SONE / (W(j) - W(i))
        END IF
      END DO
    END DO

    ! Compute Z^T * (dA - λ_i*dB) * Z for each eigenvalue
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^T * (dA - λ_i*dB) * v_i) / (v_j^T * B * v_j)] * v_j
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer = SZERO
          DO k = 1, N
            numer = numer + Z(k, j) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          
          ! Coefficient for v_j
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / denom
            ! Add contribution: F(i,j) * numer * v_j
            DO k = 1, N
              zd(k, i) = zd(k, i) + Fmat(i, j) * numer * Z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)
  IF (compute_z) THEN
    ! Copy eigenvector derivatives back to AD
    CALL SLACPY('A', N, N, zd, N, AD, LDA)
    DEALLOCATE(z, zd)
  END IF

END SUBROUTINE SSYGV_D

