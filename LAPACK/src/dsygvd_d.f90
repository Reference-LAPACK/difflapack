!  DSYGVD_D: Forward-mode differentiated DSYGVD (generalized symmetric eigenvalue)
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
SUBROUTINE DSYGVD_D(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, liwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)  ! On exit: eigenvectors if JOBZ='V'
  DOUBLE PRECISION, INTENT(INOUT) :: ad(lda, *)  ! On exit: eigenvector derivatives if JOBZ='V'
  DOUBLE PRECISION, INTENT(INOUT) :: b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)
  
  ! Local: copy of eigenvectors for computation
  DOUBLE PRECISION, ALLOCATABLE :: z(:,:), zd(:,:)

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k, lwmin, liwmin
  DOUBLE PRECISION :: lambda_i, vBv, v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z, lquery

  ! Local Arrays
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSYGVD, DGEMM, DHADAMARD, DLACPY

  compute_z = LSAME(jobz, 'V')

  IF (N <= 1) THEN
    LWMIN = 1
    LIWMIN = 1
  ELSE IF (compute_z) THEN
    LWMIN = 1 + 6 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = 2 * N + 1
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LIWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -15
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -17
      RETURN
    END IF
  END IF
  
  ! Allocate eigenvector arrays
  IF (compute_z) THEN
    ALLOCATE(z(N, N), zd(N, N))
  END IF
  
  ! Save original B matrix (routine modifies it)
  ALLOCATE(B_orig(N, N))
  CALL DLACPY('A', N, N, B, LDB, B_orig, N)

  ! Call DSYGVD to get eigenvalues and eigenvectors
  ! On exit, A contains eigenvectors if JOBZ='V'
  CALL DSYGVD(itype, jobz, uplo, N, A, LDA, B, LDB, W, WORK, LWORK, IWORK, LIWORK, INFO)

  IF (INFO /= 0) THEN
    IF (compute_z) DEALLOCATE(z, zd)
    RETURN
  END IF
  
  ! Copy eigenvectors from A to Z (A contains eigenvectors on exit)
  IF (compute_z) THEN
    CALL DLACPY('A', N, N, A, LDA, Z, N)
    ! Initialize zd
    zd = DZERO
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
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = DZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL DGEMM('N', 'N', N, N, N, DONE, AD, LDA, Z, N, DZERO, dA_v, N)
    CALL DGEMM('N', 'N', N, N, N, DONE, BD, LDB, Z, N, DZERO, dB_v, N)
    CALL DGEMM('N', 'N', N, N, N, DONE, B_orig, N, Z, N, DZERO, B_v, N)
  END IF

  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = DZERO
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
    ! Eigenvalues only - need to compute eigenvectors internally for derivatives
    ! For now, set derivatives to zero if eigenvectors not computed
    DO i = 1, N
      WD(i) = DZERO
    END DO
  END IF

  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = DZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = DONE / (W(i) - W(j))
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
      v_dB_v = DZERO
      DO k = 1, N
        v_dB_v = v_dB_v + Z(k, i) * dB_v(k, i)
      END DO
      DO k = 1, N
        ZD(k, i) = ZD(k, i) - 0.5D0 * (v_dB_v / vBv_vec(i)) * Z(k, i)
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

    DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)
  IF (compute_z) THEN
    ! Copy eigenvector derivatives back to AD
    CALL DLACPY('A', N, N, ZD, N, AD, LDA)
    DEALLOCATE(z, zd)
  END IF

END SUBROUTINE DSYGVD_D

