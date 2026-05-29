! CHBGV_D: Derivative of CHBGV (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE CHBGV_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ab(ldab, *)  ! Banded Hermitian matrix A
  COMPLEX, INTENT(INOUT) :: abd(ldab, *)  ! Derivative of banded Hermitian matrix A
  COMPLEX, INTENT(INOUT) :: bb(ldbb, *)  ! Banded Hermitian matrix B
  COMPLEX, INTENT(IN) :: bbd(ldbb, *)  ! Derivative of banded Hermitian matrix B
  REAL, INTENT(OUT) :: w(*)  ! Eigenvalues (real for Hermitian)
  REAL, INTENT(OUT) :: wd(*)  ! Eigenvalue derivatives
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)
  
  ! Local: expand banded to full for derivative computation
  COMPLEX, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX, ALLOCATABLE :: z(:,:), zd(:,:)
  COMPLEX, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  COMPLEX, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  
  ! Parameters
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-8
  REAL, PARAMETER :: DEF_TOL = 1.0E-10
  
  ! Local Scalars
  INTEGER :: i, j, k, lwork_chbgv
  REAL :: lambda_i
  COMPLEX :: v_dA_v, v_dB_v, numer, denom
  REAL :: diff_mag
  COMPLEX, ALLOCATABLE :: z_chbgv(:,:)  ! Local Z for CHBGV call
  COMPLEX, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)  ! Local copies of banded matrices
  LOGICAL :: compute_z
  COMPLEX, ALLOCATABLE :: work_chbgv(:)
  REAL, ALLOCATABLE :: rwork_chbgv(:)
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: CHBGV, CGEMM, CHADAMARD, CLACPY
  
  compute_z = LSAME(jobz, 'V')
  
  ! Initialize INFO to 0
  INFO = 0
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  ! Always allocate z and zd for output (even if JOBZ='N', we still need them for derivative computation)
  ALLOCATE(z(N, N), zd(N, N))
  
  ! Expand banded matrices to full
  ! AB is stored in banded format: ab(kd+1+i-j, j) = A(i,j) for j<=i<=min(n, j+kd)
  a_full = CZERO
  ad_full = CZERO
  b_full = CZERO
  bd_full = CZERO
  
  IF (LSAME(uplo, 'U')) THEN
    ! Upper triangular banded storage
    ! For UPLO='U': AB(KD+1+i-j, j) = A(i,j) for max(1, j-KD)<=i<=j
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        a_full(i, j) = AB(KD+1+i-j, j)
        ad_full(i, j) = ABD(KD+1+i-j, j)
        a_full(j, i) = CONJG(a_full(i, j))  ! Hermitian
        ad_full(j, i) = CONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = CONJG(b_full(i, j))  ! Hermitian
        bd_full(j, i) = CONJG(bd_full(i, j))
      END DO
    END DO
  ELSE
    ! Lower triangular banded storage
    ! For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n, j+kd)
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = CONJG(a_full(i, j))  ! Hermitian
        ad_full(j, i) = CONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = CONJG(b_full(i, j))  ! Hermitian
        bd_full(j, i) = CONJG(bd_full(i, j))
      END DO
    END DO
  END IF
  
  ! Save original B matrix (CHBGV modifies it)
  ALLOCATE(B_orig(N, N))
  CALL CLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Make local copies of banded matrices (CHBGV modifies them)
  ALLOCATE(ab_local(LDAB, N), bb_local(LDBB, N))
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO
  
  ! Call CHBGV to get eigenvalues and eigenvectors
  ! CHBGV signature: CHBGV(JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, RWORK, INFO)
  ! Note: CHBGV doesn't take ITYPE - it always solves A*x = λ*B*x (ITYPE=1)
  ! KA and KB are both KD for Hermitian banded matrices
  ! Allocate workspace for CHBGV
  ! CHBGV requires workspace of size at least 3*N for WORK and 3*N for RWORK
  ! For JOBZ='V', may need more workspace
  ! Use larger workspace for safety
  IF (compute_z) THEN
    lwork_chbgv = MAX(1, 10*N*N)
  ELSE
    lwork_chbgv = MAX(1, 10*3*N)
  END IF
  ALLOCATE(work_chbgv(lwork_chbgv), rwork_chbgv(MAX(1, 10*3*N)))
  ! Allocate local Z array for CHBGV (it requires Z even if JOBZ='N')
  ALLOCATE(z_chbgv(N, N))
  CALL CHBGV(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_chbgv, N, work_chbgv, rwork_chbgv, INFO)
  DEALLOCATE(work_chbgv, rwork_chbgv, ab_local, bb_local)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig, z_chbgv)
    IF (compute_z) DEALLOCATE(z, zd)
    RETURN
  END IF
  
  ! Copy eigenvectors from z_chbgv to Z if JOBZ='V'
  IF (compute_z) THEN
    CALL CLACPY('A', N, N, z_chbgv, N, Z, N)
    zd = CZERO
  END IF
  DEALLOCATE(z_chbgv)
  
  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig, z, zd)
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
    WD(i) = 0.0E0
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO
  
  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL CGEMM('N', 'N', N, N, N, CONE, ad_full, N, Z, N, CZERO, dA_v, N)
    CALL CGEMM('N', 'N', N, N, N, CONE, bd_full, N, Z, N, CZERO, dB_v, N)
    ! Use original B matrix
    CALL CGEMM('N', 'N', N, N, N, CONE, B_orig, N, Z, N, CZERO, B_v, N)
  END IF
  
  ! Compute v_i^H * B * v_i for all i (Hermitian inner product)
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = 0.0E0
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + REAL(CONJG(Z(k, i)) * B_v(k, i))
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
      
      ! v_i^H * dA * v_i (Hermitian inner product)
      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + CONJG(Z(k, i)) * dA_v(k, i)
      END DO
      
      ! v_i^H * dB * v_i (Hermitian inner product)
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + CONJG(Z(k, i)) * dB_v(k, i)
      END DO
      
      ! dλ_i = (v_i^H * (dA - λ_i*dB) * v_i) / (v_i^H * B * v_i)
      ! Note: For Hermitian matrices, inner products are real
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
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^H * (dA - λ_i*dB) * v_i) / (v_j^H * B * v_j)] * v_j
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^H * (dA - λ_i*dB) * v_i (Hermitian inner product)
          numer = CZERO
          DO k = 1, N
            numer = numer + CONJG(Z(k, j)) * (dA_v(k, i) - CMPLX(lambda_i, 0.0E0) * dB_v(k, i))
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

END SUBROUTINE CHBGV_D
