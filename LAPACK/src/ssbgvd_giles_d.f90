! SSBGVD_D: Derivative of SSBGVD (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE SSBGVD_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, iwork, iworkd, liwork, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, liwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: ab(ldab, *)  ! On exit: eigenvectors if JOBZ='V' (full storage)
  REAL, INTENT(INOUT) :: abd(ldab, *)  ! On exit: eigenvector derivatives if JOBZ='V'
  REAL, INTENT(INOUT) :: bb(ldbb, *)
  REAL, INTENT(IN) :: bbd(ldbb, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*), iworkd(*)
  
  ! Local: expand banded to full for derivative computation
  REAL, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  REAL, ALLOCATABLE :: z(:,:), zd(:,:)
  REAL, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  REAL, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  
  ! Workspace for SSBGVD call
  INTEGER :: lwork_ssbgvd, liwork_ssbgvd
  REAL, ALLOCATABLE :: work_ssbgvd(:)
  INTEGER, ALLOCATABLE :: iwork_ssbgvd(:)
  
  ! Local copies of banded matrices for SSBGVD call
  REAL, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)
  
  ! Temporary Z for SSBGVD call (SSBGVD takes Z as parameter, not returns in AB)
  REAL, ALLOCATABLE :: z_temp(:,:)
  
  ! Parameters
  REAL, PARAMETER :: SZERO = 0.0D0
  REAL, PARAMETER :: SONE = 1.0D0
  REAL, PARAMETER :: EIG_TOL = 1.0E-8
  REAL, PARAMETER :: DEF_TOL = 1.0E-10
  
  ! Local Scalars
  INTEGER :: i, j, k
  REAL :: lambda_i, v_dA_v, v_dB_v, numer, denom
  REAL :: diff_mag
  LOGICAL :: compute_z
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: SSBGVD, SGEMM, SHADAMARD, SLACPY
  
  compute_z = LSAME(jobz, 'V')
  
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
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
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
  
  ! Save original B matrix (SSBGVD modifies it)
  ALLOCATE(B_orig(N, N))
  CALL SLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Allocate local copies of banded matrices (SSBGVD modifies them)
  ALLOCATE(ab_local(LDAB, N), bb_local(LDBB, N))
  CALL SLACPY('A', LDAB, N, AB, LDAB, ab_local, LDAB)
  CALL SLACPY('A', LDBB, N, BB, LDBB, bb_local, LDBB)
  
  ! Allocate workspace for SSBGVD
  ! SSBGVD workspace requirements (from LAPACK source ssbgvd.f):
  !   For JOBZ='V' and N>1: LWORK >= 1 + 5*N + 2*N**2, LIWORK >= 3 + 5*N
  !   For JOBZ='N' and N>1: LWORK >= 2*N, LIWORK >= 1
  !   For N<=1: LWORK >= 1, LIWORK >= 1
  IF (N <= 1) THEN
    lwork_ssbgvd = 1000
    liwork_ssbgvd = 1000
  ELSE IF (compute_z) THEN
    lwork_ssbgvd = 10 * (1 + 5*N + 2*N*N)
    liwork_ssbgvd = 10 * (3 + 5*N)
  ELSE
    lwork_ssbgvd = 10 * (2*N)
    liwork_ssbgvd = 1000
  END IF
  
  lwork_ssbgvd = MAX(lwork_ssbgvd, 1000)
  liwork_ssbgvd = MAX(liwork_ssbgvd, 1000)
  
  ALLOCATE(work_ssbgvd(lwork_ssbgvd), iwork_ssbgvd(liwork_ssbgvd))
  
  ! Call SSBGVD to get eigenvalues and eigenvectors
  ! SSBGVD signature matches DSBGVD: (JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, LWORK, IWORK, LIWORK, INFO)
  ! Note: SSBGVD always solves A*x = λ*B*x (equivalent to ITYPE=1), so we don't pass ITYPE
  ! KA and KB are both KD for symmetric banded matrices
  IF (compute_z) THEN
    ALLOCATE(z_temp(N, N))
    z_temp = SZERO
    CALL SSBGVD(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_temp, N, work_ssbgvd, lwork_ssbgvd, iwork_ssbgvd, liwork_ssbgvd, INFO)
  ELSE
    ! For JOBZ='N', we still need a dummy Z array
    ALLOCATE(z_temp(1, 1))
    CALL SSBGVD(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_temp, 1, work_ssbgvd, lwork_ssbgvd, iwork_ssbgvd, liwork_ssbgvd, INFO)
    DEALLOCATE(z_temp)
  END IF
  
  DEALLOCATE(work_ssbgvd, iwork_ssbgvd)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig, ab_local, bb_local)
    IF (compute_z) THEN
      IF (ALLOCATED(z_temp)) DEALLOCATE(z_temp)
      DEALLOCATE(z, zd)
    END IF
    RETURN
  END IF
  
  ! Copy eigenvectors from z_temp to Z
  IF (compute_z) THEN
    CALL SLACPY('A', N, N, z_temp, N, Z, N)
    zd = SZERO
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
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full, ab_local, bb_local)
        IF (compute_z) THEN
          IF (ALLOCATED(z_temp)) DEALLOCATE(z_temp)
          DEALLOCATE(z, zd, Fmat)
        END IF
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
  DEALLOCATE(B_orig, a_full, ad_full, b_full, bd_full, ab_local, bb_local)
  IF (compute_z) THEN
    DEALLOCATE(z, zd)
  END IF
  
END SUBROUTINE SSBGVD_D
