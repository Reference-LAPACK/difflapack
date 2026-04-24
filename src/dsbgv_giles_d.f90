! DSBGV_D: Derivative of DSBGV (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE DSBGV_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *)  ! On exit: eigenvectors if JOBZ='V' (full storage)
  DOUBLE PRECISION, INTENT(INOUT) :: abd(ldab, *)  ! On exit: eigenvector derivatives if JOBZ='V'
  DOUBLE PRECISION, INTENT(INOUT) :: bb(ldbb, *)  ! Modified by DSBGV
  DOUBLE PRECISION, INTENT(IN) :: bbd(ldbb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION :: work(*), workd(*)
  
  ! Local: expand banded to full for derivative computation
  DOUBLE PRECISION, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: z(:,:), zd(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: z_temp(:,:)  ! Temporary Z for DSBGV call
  DOUBLE PRECISION, ALLOCATABLE :: ab_local(:,:)  ! Local copy of AB for DSBGV call
  DOUBLE PRECISION, ALLOCATABLE :: bb_local(:,:)  ! Local copy of BB for DSBGV call
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: work_dsbgv(:)  ! Workspace for DSBGV
  
  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  
  ! Local Scalars
  INTEGER :: i, j, k
  INTEGER :: lwork_dsbgv, ldz_temp
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSBGV, DGEMM, DHADAMARD, DLACPY
  
  compute_z = LSAME(jobz, 'V')
  
  ! Initialize INFO to 0
  INFO = 0
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  IF (compute_z) THEN
    ALLOCATE(z(N, N), zd(N, N))
  END IF
  
  ! Expand banded matrices to full
  ! AB is stored in banded format: ab(kd+1+i-j, j) = A(i,j) for j<=i<=min(n, j+kd)
  a_full = DZERO
  ad_full = DZERO
  b_full = DZERO
  bd_full = DZERO
  
  IF (LSAME(uplo, 'U')) THEN
    ! Upper triangular banded storage
    ! For UPLO='U': AB(KD+1+i-j, j) = A(i,j) for max(1, j-KD)<=i<=j
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        a_full(i, j) = AB(KD+1+i-j, j)
        ad_full(i, j) = ABD(KD+1+i-j, j)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
      END DO
    END DO
  ELSE
    ! Lower triangular banded storage
    ! For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n, j+kd)
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
      END DO
    END DO
  END IF
  
  ! Save original B matrix (DSBGV modifies it)
  ALLOCATE(B_orig(N, N))
  CALL DLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Create local copies of AB and BB for DSBGV call (can't modify assumed-size arrays directly)
  ALLOCATE(ab_local(LDAB, N), bb_local(LDBB, N))
  ! Initialize from input arrays
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO
  
  ! Allocate workspace for DSBGV
  ! DSBGV requires workspace of size at least 3*N
  lwork_dsbgv = MAX(1, 3*N)
  ALLOCATE(work_dsbgv(lwork_dsbgv))
  
  ! DSBGV requires a Z array for eigenvectors
  ! Allocate Z_temp for DSBGV call
  ! Note: DSBGV always requires Z with LDZ >= N, even for JOBZ='N'
  ldz_temp = N
  ALLOCATE(z_temp(ldz_temp, N))
  
  ! Call DSBGV to get eigenvalues and eigenvectors
  ! DSBGV signature: DSBGV(JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, INFO)
  ! Note: DSBGV doesn't take ITYPE - it always solves A*x = λ*B*x (ITYPE=1)
  ! KA and KB are both KD for symmetric banded matrices
  ! Use local copies of AB and BB
  CALL DSBGV(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_temp, ldz_temp, work_dsbgv, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(work_dsbgv, ab_local, bb_local)
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) THEN
      DEALLOCATE(z, zd, z_temp)
    ELSE
      DEALLOCATE(z_temp)
    END IF
    RETURN
  END IF
  
  DEALLOCATE(work_dsbgv, ab_local, bb_local)
  
  ! Copy eigenvectors from z_temp to Z
  IF (compute_z) THEN
    CALL DLACPY('A', N, N, z_temp, ldz_temp, Z, N)
    ZD = DZERO
    DEALLOCATE(z_temp)
  ELSE
    DEALLOCATE(z_temp)
  END IF
  
  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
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
    CALL DGEMM('N', 'N', N, N, N, DONE, ad_full, N, Z, N, DZERO, dA_v, N)
    CALL DGEMM('N', 'N', N, N, N, DONE, bd_full, N, Z, N, DZERO, dB_v, N)
    ! Use original B matrix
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
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z, zd, Fmat)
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
  DEALLOCATE(B_orig, a_full, ad_full, b_full, bd_full)
  IF (compute_z) THEN
    DEALLOCATE(z, zd)
  END IF
  
END SUBROUTINE DSBGV_D
