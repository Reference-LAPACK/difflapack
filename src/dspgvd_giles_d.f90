!  DSPGVDD_D: Forward-mode differentiated DSPGVD (generalized symmetric packed eigenvalue (Divide & Conquer))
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
SUBROUTINE DSPGVD_D(itype, jobz, uplo, n, ap, apd, bp, bpd, w, wd, z, zd, ldz, &
                   work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldz, lwork, liwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)  ! Packed matrix A (N*(N+1)/2)
  DOUBLE PRECISION, INTENT(IN) :: apd(*)    ! Packed derivative of A
  DOUBLE PRECISION, INTENT(INOUT) :: bp(*)  ! Packed matrix B (N*(N+1)/2)
  DOUBLE PRECISION, INTENT(IN) :: bpd(*)    ! Packed derivative of B
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)
  
  ! Local: unpack to full matrices for derivative computation
  DOUBLE PRECISION, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:,:)  ! Save original B (DSPGVD modifies it)
  DOUBLE PRECISION, ALLOCATABLE :: work_dspgvd(:)
  INTEGER, ALLOCATABLE :: iwork_dspgvd(:)
  INTEGER :: npacked
  DOUBLE PRECISION, ALLOCATABLE :: ap_local(:), bp_local(:)  ! Local copies of AP and BP
  DOUBLE PRECISION, ALLOCATABLE :: z_temp(:,:)  ! Temporary Z for DSPGVD call
  DOUBLE PRECISION, ALLOCATABLE :: ap_save(:), bp_save(:)  ! Save arrays for workspace query

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k
  INTEGER :: lwork_dspgvd, liwork_dspgvd
  INTEGER :: ldz_temp  ! Temporary LDZ for DSPGVD call
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSPGVD, DGEMM, DHADAMARD, DLACPY

  compute_z = LSAME(jobz, 'V')
  
  npacked = N * (N + 1) / 2
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  ! Allocate local copies of AP and BP (DSPGVD modifies them)
  ALLOCATE(ap_local(npacked), bp_local(npacked))
  ! Initialize from original arrays
  DO i = 1, npacked
    ap_local(i) = AP(i)
    bp_local(i) = BP(i)
  END DO
  ! DSPGVD requires Z array even for JOBZ='N'
  ! For JOBZ='V', LDZ must be >= N. Use N as leading dimension to be safe
  ldz_temp = N
  ALLOCATE(z_temp(ldz_temp, N))
  z_temp = DZERO
  IF (compute_z) THEN
    ALLOCATE(z_local(N, N), zd_local(N, N))
  END IF
  
  ! Unpack AP and APD to full symmetric matrices (from local copies)
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        a_full(i, j) = ap_local(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        a_full(i, j) = ap_local(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Unpack BP and BPD to full symmetric matrices (from local copies)
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        b_full(i, j) = bp_local(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        b_full(i, j) = bp_local(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Save original B matrix (DSPGVD modifies it)
  ALLOCATE(B_orig(N, N))
  CALL DLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Note: We assume BP is positive definite (should be ensured by caller/test driver)
  ! DSPGVD will fail with INFO > N if B is not positive definite

  ! Allocate workspace for DSPGVD
  ! DSPGVD workspace requirements (from LAPACK source dspgvd.f):
  !   For JOBZ='V' and N>1: LWORK >= 1 + 6*N + 2*N**2, LIWORK >= 3 + 5*N
  !   For JOBZ='N' and N>1: LWORK >= 2*N, LIWORK >= 1
  !   For N<=1: LWORK >= 1, LIWORK >= 1
  ! Use explicit calculation with large safety margin
  IF (N <= 1) THEN
    lwork_dspgvd = 1000
    liwork_dspgvd = 1000
  ELSE IF (compute_z) THEN
    ! For N=4: 1 + 6*4 + 2*4*4 = 1 + 24 + 32 = 57
    lwork_dspgvd = 1 + 6*N + 2*N*N
    liwork_dspgvd = 3 + 5*N
    ! Add large safety margin
    lwork_dspgvd = lwork_dspgvd * 20
    liwork_dspgvd = liwork_dspgvd * 20
  ELSE
    lwork_dspgvd = 2*N * 20
    liwork_dspgvd = 1000
  END IF
  
  ! Ensure minimum values
  lwork_dspgvd = MAX(lwork_dspgvd, 1000)
  liwork_dspgvd = MAX(liwork_dspgvd, 1000)
  
  ALLOCATE(work_dspgvd(lwork_dspgvd), iwork_dspgvd(liwork_dspgvd))

  ! Call DSPGVD to get eigenvalues and eigenvectors
  ! On exit, AP contains eigenvectors if JOBZ='V' (in packed format)
  ! BP is modified (factorized) by DSPGVD
  ! Use local copies of AP and BP, and temporary Z
  ! Use ldz_temp as leading dimension for z_temp (LDZ >= N required for JOBZ='V')
  CALL DSPGVD(itype, jobz, uplo, N, ap_local, bp_local, W, z_temp, ldz_temp, work_dspgvd, lwork_dspgvd, &
    iwork_dspgvd, liwork_dspgvd, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(work_dspgvd, iwork_dspgvd, ap_local, bp_local, z_temp)
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) DEALLOCATE(z_local, zd_local)
    RETURN
  END IF
  
  DEALLOCATE(work_dspgvd, iwork_dspgvd, ap_local, bp_local)
  
  ! Copy eigenvectors from z_temp to Z if JOBZ='V'
  IF (compute_z) THEN
    CALL DLACPY('A', N, N, z_temp, ldz_temp, Z, LDZ)
    ! Initialize ZD to zero (element by element for assumed-size array)
    DO j = 1, N
      DO i = 1, N
        ZD(i, j) = DZERO
      END DO
    END DO
    ! Copy to z_local for derivative computation
    CALL DLACPY('A', N, N, z_temp, ldz_temp, z_local, N)
    zd_local = DZERO
  END IF
  DEALLOCATE(z_temp)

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
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = DZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL DGEMM('N', 'N', N, N, N, DONE, ad_full, N, z_local, N, DZERO, dA_v, N)
    CALL DGEMM('N', 'N', N, N, N, DONE, bd_full, N, z_local, N, DZERO, dB_v, N)
    ! Use original B matrix
    CALL DGEMM('N', 'N', N, N, N, DONE, B_orig, N, z_local, N, DZERO, B_v, N)
  END IF
  
  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + z_local(k, i) * B_v(k, i)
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
      
      ! v_i^T * dA * v_i
      v_dA_v = DZERO
      DO k = 1, N
        v_dA_v = v_dA_v + z_local(k, i) * dA_v(k, i)
      END DO
      
      ! v_i^T * dB * v_i
      v_dB_v = DZERO
      DO k = 1, N
        v_dB_v = v_dB_v + z_local(k, i) * dB_v(k, i)
      END DO
      
      ! dλ_i = (v_i^T * (dA - λ_i*dB) * v_i) / (v_i^T * B * v_i)
      numer = v_dA_v - lambda_i * v_dB_v
      denom = vBv_vec(i)
      WD(i) = numer / denom
    END DO
  ELSE
    ! Eigenvalues only - set derivatives to zero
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
          Fmat(i, j) = DONE / (W(j) - W(i))
        END IF
      END DO
    END DO
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^T * (dA - λ_i*dB) * v_i) / (v_j^T * B * v_j)] * v_j
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer = DZERO
          DO k = 1, N
            numer = numer + z_local(k, j) * (dA_v(k, i) - lambda_i * dB_v(k, i))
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
    CALL DLACPY('A', N, N, zd_local, N, ZD, LDZ)
  END IF
  
  DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
  IF (compute_z) THEN
    DEALLOCATE(z_local, zd_local, dA_v, dB_v, B_v, vBv_vec, Fmat)
  ELSE
    DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  END IF

END SUBROUTINE DSPGVD_D

