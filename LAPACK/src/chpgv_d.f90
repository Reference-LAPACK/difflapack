!  CHPGV_D: Forward-mode differentiated DSPGV (generalized symmetric packed eigenvalue)
!
!  Solves generalized symmetric eigenvalue problem: A*x = λ*B*x
!  where A and B are symmetric matrices stored in packed format, and B is positive definite.
!
!  Packed format: AP stores N*(N+1)/2 elements of the matrix
!  For UPLO='U': AP(i+(j-1)*j/2) = A(i,j) for 1<=i<=j
!  For UPLO='L': AP(i+(j-1)*(2*n-j)/2) = A(i,j) for j<=i<=n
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
SUBROUTINE CHPGV_D(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                   work, workd, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldz, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ap(*)  ! Packed matrix A (N*(N+1)/2)
  COMPLEX, INTENT(IN) :: apd(*)    ! Packed derivative of A
  COMPLEX, INTENT(INOUT) :: bp(*)  ! Packed matrix B (N*(N+1)/2)
  COMPLEX, INTENT(IN) :: bpd(*)    ! Packed derivative of B
  REAL, INTENT(OUT) :: w(*)  ! Eigenvalues (real for Hermitian)
  REAL, INTENT(OUT) :: wd(*)  ! Eigenvalue derivatives (real)
  COMPLEX, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX :: work(*), workd(*)
  
  ! Local: unpack to full matrices for derivative computation
  COMPLEX, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  COMPLEX, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  COMPLEX, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  COMPLEX, ALLOCATABLE :: B_orig(:,:)  ! Save original B (DSPGV modifies it)

  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-4
  REAL, PARAMETER :: DEF_TOL = 1.0E-6

  ! Local Scalars
  INTEGER :: i, j, k, lrwork_chpgv
  REAL :: lambda_i
  COMPLEX :: v_dA_v, v_dB_v, numer
  REAL :: denom, diff_mag
  LOGICAL :: compute_z
  REAL, ALLOCATABLE :: rwork_chpgv(:)
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: CHPGV, CGEMM, CHADAMARD, CLACPY

  compute_z = LSAME(jobz, 'V')
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  IF (compute_z) THEN
    ALLOCATE(z_local(N, N), zd_local(N, N))
  END IF
  
  ! Unpack AP and APD to full Hermitian matrices
  ! For Hermitian matrices in packed format, we store the lower triangle
  ! and the upper triangle is the conjugate transpose
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        a_full(i, j) = AP(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = CONJG(AP(k))  ! Hermitian: upper = conj(lower)
        ad_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        a_full(i, j) = AP(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = CONJG(AP(k))  ! Hermitian: upper = conj(lower)
        ad_full(j, i) = CONJG(APD(k))
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Unpack BP and BPD to full Hermitian matrices
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        b_full(i, j) = BP(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = CONJG(BP(k))  ! Hermitian: upper = conj(lower)
        bd_full(j, i) = CONJG(BPD(k))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        b_full(i, j) = BP(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = CONJG(BP(k))  ! Hermitian: upper = conj(lower)
        bd_full(j, i) = CONJG(BPD(k))
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Save original B matrix (DSPGV modifies it)
  ALLOCATE(B_orig(N, N))
  CALL CLACPY('A', N, N, b_full, N, B_orig, N)

  ! Call CHPGV to get eigenvalues and eigenvectors
  ! On exit, AP contains eigenvectors if JOBZ='V' (in packed format)
  ! BP is modified (factorized) by CHPGV
  ! CHPGV signature: (ITYPE, JOBZ, UPLO, N, AP, BP, W, Z, LDZ, WORK, RWORK, INFO)
  ! Allocate RWORK for CHPGV
  lrwork_chpgv = MAX(1, 3*N-2)
  ALLOCATE(rwork_chpgv(lrwork_chpgv))
  CALL CHPGV(itype, jobz, uplo, N, AP, BP, W, Z, LDZ, WORK, rwork_chpgv, INFO)
  DEALLOCATE(rwork_chpgv)

  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) DEALLOCATE(z_local, zd_local)
    RETURN
  END IF
  
  ! Copy eigenvectors from Z to z_local (Z is already in full format from DSPGV)
  IF (compute_z) THEN
    CALL CLACPY('A', N, N, Z, LDZ, z_local, N)
    zd_local = CZERO
  END IF

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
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
    WD(i) = CZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL CGEMM('N', 'N', N, N, N, CONE, ad_full, N, z_local, N, CZERO, dA_v, N)
    CALL CGEMM('N', 'N', N, N, N, CONE, bd_full, N, z_local, N, CZERO, dB_v, N)
    ! Use original B matrix
    CALL CGEMM('N', 'N', N, N, N, CONE, B_orig, N, z_local, N, CZERO, B_v, N)
  END IF
  
  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = 0.0E0
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + REAL(z_local(k, i) * CONJG(B_v(k, i)))
      END DO
      ! Check for near-defective case
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z_local, zd_local, Fmat)
        RETURN
      END IF
    END DO
    
    ! Compute eigenvalue derivatives
    DO i = 1, N
      lambda_i = W(i)
      
      ! v_i^H * dA * v_i (Hermitian inner product)
      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + CONJG(z_local(k, i)) * dA_v(k, i)
      END DO
      
      ! v_i^H * dB * v_i (Hermitian inner product)
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + CONJG(z_local(k, i)) * dB_v(k, i)
      END DO
      
      ! dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
      numer = v_dA_v - CMPLX(lambda_i, 0.0E0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = REAL(numer) / denom
    END DO
  ELSE
    ! Eigenvalues only - set derivatives to zero
    DO i = 1, N
      WD(i) = 0.0E0
    END DO
  END IF
  
  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = CZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = CONE / (W(j) - W(i))
        END IF
      END DO
    END DO
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^T * (dA - λ_i*dB) * v_i) / (v_j^T * B * v_j)] * v_j
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^H * (dA - λ_i*dB) * v_i (Hermitian inner product)
          numer = CZERO
          DO k = 1, N
            numer = numer + CONJG(z_local(k, j)) * (dA_v(k, i) - CMPLX(lambda_i, 0.0E0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          
          ! Add contribution: F(i,j) * (numer/denom) * v_j
          DO k = 1, N
            zd_local(k, i) = zd_local(k, i) + Fmat(i, j) * (numer / denom) * z_local(k, j)
          END DO
        END IF
      END DO
    END DO
    
    ! Copy results back to output arrays
    CALL CLACPY('A', N, N, zd_local, N, ZD, LDZ)
  END IF
  
  DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
  IF (compute_z) THEN
    DEALLOCATE(z_local, zd_local, dA_v, dB_v, B_v, vBv_vec, Fmat)
  ELSE
    DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  END IF

END SUBROUTINE CHPGV_D

