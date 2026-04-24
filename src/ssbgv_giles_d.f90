! SSBGV_D: Derivative of SSBGV (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE SSBGV_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: ab(ldab, *)  ! On exit: eigenvectors if JOBZ='V' (full storage)
  REAL, INTENT(INOUT) :: abd(ldab, *)  ! On exit: eigenvector derivatives if JOBZ='V'
  REAL, INTENT(INOUT) :: bb(ldbb, *)
  REAL, INTENT(IN) :: bbd(ldbb, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  REAL :: work(*), workd(*)
  
  ! Local: expand banded to full for derivative computation
  REAL, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  REAL, ALLOCATABLE :: z(:,:), zd(:,:)
  REAL, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  REAL, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  
  ! Parameters
  REAL, PARAMETER :: SZERO = 0.0D0
  REAL, PARAMETER :: SONE = 1.0D0
  REAL, PARAMETER :: EIG_TOL = 1.0E-8
  REAL, PARAMETER :: DEF_TOL = 1.0E-10
  
  ! Local Scalars
  INTEGER :: i, j, k
  INTEGER :: lwork_ssbgv
  REAL :: lambda_i, v_dA_v, v_dB_v, numer, denom
  REAL :: diff_mag
  LOGICAL :: compute_z
  REAL, ALLOCATABLE :: z_ssbgv(:,:)  ! Local Z for SSBGV call
  REAL, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)  ! Local copies of banded matrices
  REAL, ALLOCATABLE :: work_ssbgv(:)  ! Workspace for SSBGV
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: SSBGV, SGEMM, SHADAMARD, SLACPY
  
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
  a_full = SZERO
  ad_full = SZERO
  b_full = SZERO
  bd_full = SZERO
  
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
  
  ! Save original B matrix (SSBGV modifies it)
  ALLOCATE(B_orig(N, N))
  CALL SLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Make local copies of banded matrices (SSBGV modifies them)
  ALLOCATE(ab_local(LDAB, N), bb_local(LDBB, N))
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO
  
  ! Call SSBGV to get eigenvalues and eigenvectors
  ! SSBGV signature: SSBGV(JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, INFO)
  ! Note: SSBGV doesn't take ITYPE - it always solves A*x = λ*B*x (ITYPE=1)
  ! KA and KB are both KD for symmetric banded matrices
  ! Allocate workspace for SSBGV
  ! SSBGV requires workspace of size at least 3*N
  lwork_ssbgv = MAX(1, 3*N)
  ALLOCATE(work_ssbgv(lwork_ssbgv))
  ! Allocate local Z array for SSBGV (it requires Z even if JOBZ='N')
  ALLOCATE(z_ssbgv(N, N))
  CALL SSBGV(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_ssbgv, N, work_ssbgv, INFO)
  DEALLOCATE(work_ssbgv, ab_local, bb_local)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig, z_ssbgv)
    IF (compute_z) DEALLOCATE(z, zd)
    RETURN
  END IF
  
  ! Copy eigenvectors from z_ssbgv to Z if JOBZ='V'
  IF (compute_z) THEN
    CALL SLACPY('A', N, N, z_ssbgv, N, Z, N)
    zd = SZERO
  END IF
  DEALLOCATE(z_ssbgv)
  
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
    WD(i) = SZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = SZERO
      END DO
    END IF
  END DO
  
  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL SGEMM('N', 'N', N, N, N, SONE, ad_full, N, Z, N, SZERO, dA_v, N)
    CALL SGEMM('N', 'N', N, N, N, SONE, bd_full, N, Z, N, SZERO, dB_v, N)
    ! Use original B matrix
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
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z, zd, Fmat)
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
  
END SUBROUTINE SSBGV_D
