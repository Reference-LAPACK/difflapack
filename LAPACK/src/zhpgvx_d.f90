!  DSPGVXX_D: Forward-mode differentiated DSPGVX (generalized symmetric packed eigenvalue (Expert))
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
SUBROUTINE ZHPGVX_D(itype, jobz, range, uplo, n, ap, apd, bp, bpd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, lwork, rwork, rworkd, lrwork, iwork, ifail, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldz, lwork, n, il, iu
  INTEGER, INTENT(OUT) :: m
  CHARACTER, INTENT(IN) :: range
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ap(*)  ! Packed matrix A (N*(N+1)/2)
  COMPLEX*16, INTENT(IN) :: apd(*)    ! Packed derivative of A
  COMPLEX*16, INTENT(INOUT) :: bp(*)  ! Packed matrix B (N*(N+1)/2)
  COMPLEX*16, INTENT(IN) :: bpd(*)    ! Packed derivative of B
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)
  INTEGER, INTENT(OUT) :: ifail(*)
  INTEGER, INTENT(IN) :: lrwork
  
  ! Local: unpack to full matrices for derivative computation
  COMPLEX*16, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)  ! Real for Hermitian matrices
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)  ! Save original B (ZHPGVX modifies it)

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k
  DOUBLE PRECISION :: lambda_i  ! Eigenvalues are real for Hermitian matrices
  COMPLEX*16 :: v_dA_v, v_dB_v, numer
  DOUBLE PRECISION :: denom, diff_mag
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHPGVX, ZGEMM, ZHADAMARD, ZLACPY

  compute_z = LSAME(jobz, 'V')
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  ! Note: z_local will be allocated after M is known from DSPGVX call
  
  ! Unpack AP and APD to full symmetric matrices
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        a_full(i, j) = AP(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = CONJG(a_full(i, j))
        ad_full(j, i) = CONJG(ad_full(i, j))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        a_full(i, j) = AP(k)
        ad_full(i, j) = APD(k)
        a_full(j, i) = CONJG(a_full(i, j))
        ad_full(j, i) = CONJG(ad_full(i, j))
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Unpack BP and BPD to full symmetric matrices
  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        b_full(i, j) = BP(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = CONJG(b_full(i, j))
        bd_full(j, i) = CONJG(bd_full(i, j))
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        b_full(i, j) = BP(k)
        bd_full(i, j) = BPD(k)
        b_full(j, i) = CONJG(b_full(i, j))
        bd_full(j, i) = CONJG(bd_full(i, j))
        k = k + 1
      END DO
    END DO
  END IF
  
  ! Save original B matrix (DSPGVX modifies it)
  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, b_full, N, B_orig, N)

  ! Call DSPGVX to get eigenvalues and eigenvectors
  ! On exit, AP contains eigenvectors if JOBZ='V' (in packed format)
  ! BP is modified (factorized) by DSPGVX
  ! ZHPGVX signature: (ITYPE, JOBZ, RANGE, UPLO, N, AP, BP, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)
  CALL ZHPGVX(itype, jobz, range, uplo, N, AP, BP, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    RETURN
  END IF
  
  ! Now allocate z_local with known M
  IF (compute_z) THEN
    ALLOCATE(z_local(N, M), zd_local(N, M))
    ! Copy eigenvectors from Z to z_local (Z is already in full format from SSPGVX)
    CALL ZLACPY('A', N, N, Z, LDZ, z_local, N)
    zd_local = CZERO
  END IF

  ! Check for repeated eigenvalues
  DO i = 1, M
      DO j = i+1, M
        diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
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
    WD(i) = CZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, M, N, CONE, ad_full, N, z_local, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, M, N, CONE, bd_full, N, z_local, N, CZERO, dB_v, N)
    ! Use original B matrix
    CALL ZGEMM('N', 'N', N, M, N, CONE, B_orig, N, z_local, N, CZERO, B_v, N)
  END IF
  
  ! Compute v_i^H * B * v_i for all i (Hermitian inner product, result is real)
  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = 0.0D0
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + DBLE(CONJG(z_local(k, i)) * B_v(k, i))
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
    DO i = 1, M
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
      
      ! dλ_i = (v_i^H * (dA - λ_i*dB) * v_i) / (v_i^H * B * v_i)
      ! For Hermitian matrices, the result is real, so take the real part
      numer = v_dA_v - DCMPLX(lambda_i, 0.0D0) * v_dB_v
      denom = vBv_vec(i)  ! vBv_vec is already real
      WD(i) = DBLE(numer) / denom
    END DO
  ELSE
    ! Eigenvalues only - set derivatives to zero
    DO i = 1, M
    WD(i) = CZERO
    END DO
  END IF
  
  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    Fmat = CZERO
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = CONE / (W(j) - W(i))
        END IF
      END DO
    END DO
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^H * (dA - λ_i*dB) * v_i) / (v_j^H * B * v_j)] * v_j
    DO i = 1, M
      lambda_i = W(i)
      ! Initialize eigenvector derivative for this i
      zd_local(:, i) = CZERO
      DO j = 1, M
        IF (i /= j) THEN
          ! Compute v_j^H * (dA - λ_i*dB) * v_i (Hermitian inner product)
          numer = CZERO
          DO k = 1, N
            numer = numer + CONJG(z_local(k, j)) * (dA_v(k, i) - DCMPLX(lambda_i, 0.0D0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          
          ! Add contribution: F(i,j) * (numer/denom) * v_j
          DO k = 1, N
            zd_local(k, i) = zd_local(k, i) + Fmat(i, j) * (numer / DCMPLX(denom, 0.0D0)) * z_local(k, j)
          END DO
        END IF
      END DO
    END DO
    
    ! Copy results back to output arrays
    CALL ZLACPY('A', N, N, zd_local, N, ZD, LDZ)
  END IF
  
  DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
  IF (compute_z) THEN
    DEALLOCATE(z_local, zd_local, dA_v, dB_v, B_v, vBv_vec, Fmat)
  ELSE
    DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  END IF

END SUBROUTINE ZHPGVX_D

