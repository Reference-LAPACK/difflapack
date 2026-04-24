!  CHEGV_D: Forward-mode differentiated CHEGV (generalized Hermitian eigenvalue)
!
!  Solves generalized Hermitian eigenvalue problem: A*x = λ*B*x
!  where A and B are Hermitian, and B is positive definite.
!
!  Derivative formula (for distinct eigenvalues):
!    dλ_i = Re((v_i^H * (dA - λ_i*dB) * v_i) / (v_i^H * B * v_i))
!    where v_i are eigenvectors
!
!  For eigenvector derivatives, we use:
!    dv_i = Σ_{j≠i} [(v_j^H * (dA - λ_i*dB) * v_i) / ((λ_i - λ_j) * (v_j^H * B * v_j))] * v_j
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -300: Near-defective matrix detected (|v_i^H * B * v_i| < tol)
!    INFO = -301: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE CHEGV_D(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: SZERO = 0.0E0
  REAL, PARAMETER :: SONE = 1.0E0
  REAL, PARAMETER :: EIG_TOL = 1.0E-5
  REAL, PARAMETER :: DEF_TOL = 1.0E-6

  ! Local Scalars
  INTEGER :: i, j, k, lwmin
  REAL :: lambda_i, vBv_mag, diff_mag
  COMPLEX :: v_dA_v, v_dB_v, numer_cmplx
  REAL :: numer_real, denom

  ! Local: copy of eigenvectors for computation
  COMPLEX, ALLOCATABLE :: z(:,:), zd(:,:)

  ! Local Arrays
  COMPLEX, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:)
  COMPLEX, ALLOCATABLE :: Fmat(:,:)
  COMPLEX, ALLOCATABLE :: B_orig(:,:)  ! Save original B (CHEGV modifies it)

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: CHEGV, LSAME, CGEMM, CHADAMARD, CLACPY

  LOGICAL :: compute_z
  compute_z = LSAME(jobz, 'V')

  LWMIN = MAX(1, 2 * N - 1)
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
  CALL CLACPY('A', N, N, B, LDB, B_orig, N)

  ! Call CHEGV to get eigenvalues and eigenvectors
  CALL CHEGV(itype, jobz, uplo, N, A, LDA, B, LDB, W, WORK, LWORK, RWORK, INFO)

  IF (INFO /= 0) RETURN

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
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  CALL CGEMM('N', 'N', N, N, N, CONE, AD, LDA, Z, N, CZERO, dA_v, N)
  CALL CGEMM('N', 'N', N, N, N, CONE, BD, LDB, Z, N, CZERO, dB_v, N)
  CALL CGEMM('N', 'N', N, N, N, CONE, B, LDB, Z, N, CZERO, B_v, N)

  ! Compute v_i^H * B * v_i for all i
  DO i = 1, N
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
  DO i = 1, N
    lambda_i = W(i)
    
    ! v_i^H * dA * v_i
    v_dA_v = CZERO
    DO k = 1, N
      v_dA_v = v_dA_v + CONJG(Z(k, i)) * dA_v(k, i)
    END DO
    
    ! v_i^H * dB * v_i
    v_dB_v = CZERO
    DO k = 1, N
      v_dB_v = v_dB_v + CONJG(Z(k, i)) * dB_v(k, i)
    END DO
    
    ! dλ_i = Re((v_i^H * (dA - λ_i*dB) * v_i) / (v_i^H * B * v_i))
    numer_cmplx = v_dA_v - CMPLX(lambda_i, 0.0E0) * v_dB_v
    denom = vBv_vec(i)
    WD(i) = REAL(numer_cmplx) / denom
  END DO

  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = CZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = CMPLX(SONE / (W(j) - W(i)), 0.0E0)
        END IF
      END DO
    END DO

    ! Compute eigenvector derivatives
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^H * (dA - λ_i*dB) * v_i
          numer_cmplx = CZERO
          DO k = 1, N
            numer_cmplx = numer_cmplx + CONJG(Z(k, j)) * (dA_v(k, i) - CMPLX(lambda_i, 0.0E0) * dB_v(k, i))
          END DO
          
          ! Coefficient for v_j
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer_cmplx = numer_cmplx / CMPLX(denom, 0.0E0)
            ! Add contribution: F(i,j) * numer * v_j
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

END SUBROUTINE CHEGV_D

