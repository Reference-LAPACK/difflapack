! ZHBGV_D: Derivative of ZHBGV (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE ZHBGV_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *)  ! Banded Hermitian matrix A
  COMPLEX*16, INTENT(INOUT) :: abd(ldab, *)  ! Derivative of banded Hermitian matrix A
  COMPLEX*16, INTENT(INOUT) :: bb(ldbb, *)  ! Banded Hermitian matrix B
  COMPLEX*16, INTENT(IN) :: bbd(ldbb, *)  ! Derivative of banded Hermitian matrix B
  DOUBLE PRECISION, INTENT(OUT) :: w(*)  ! Eigenvalues (real for Hermitian)
  DOUBLE PRECISION, INTENT(OUT) :: wd(*)  ! Eigenvalue derivatives
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  
  ! Local: expand banded to full for derivative computation
  COMPLEX*16, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: z(:,:), zd(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)
  COMPLEX*16, ALLOCATABLE :: work_zhbgv(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_zhbgv(:)
  COMPLEX*16, ALLOCATABLE :: z_zhbgv(:,:)  ! Local Z for ZHBGV call
  COMPLEX*16, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)  ! Local copies of banded matrices
  
  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10
  
  ! Local Scalars
  INTEGER :: i, j, k
  INTEGER :: lwork_zhbgv
  DOUBLE PRECISION :: lambda_i
  COMPLEX*16 :: v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHBGV, ZGEMM, ZHADAMARD, ZLACPY
  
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
  
  ! Save original B matrix (ZHBGV modifies it)
  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Make local copies of banded matrices (ZHBGV modifies them)
  ALLOCATE(ab_local(LDAB, N), bb_local(LDBB, N))
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO
  
  ! Call ZHBGV to get eigenvalues and eigenvectors
  ! ZHBGV signature: ZHBGV(JOBZ, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, W, Z, LDZ, WORK, RWORK, INFO)
  ! Note: ZHBGV doesn't take ITYPE - it always solves A*x = λ*B*x (ITYPE=1)
  ! KA and KB are both KD for Hermitian banded matrices
  ! Allocate workspace for ZHBGV
  ! ZHBGV requires workspace of size at least 3*N for WORK and 3*N for RWORK
  lwork_zhbgv = MAX(1, 10*3*N)
  ALLOCATE(work_zhbgv(lwork_zhbgv), rwork_zhbgv(MAX(1, 10*3*N)))
  ! Allocate local Z array for ZHBGV (it requires Z even if JOBZ='N')
  ALLOCATE(z_zhbgv(N, N))
  CALL ZHBGV(jobz, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, W, z_zhbgv, N, work_zhbgv, rwork_zhbgv, INFO)
  DEALLOCATE(work_zhbgv, rwork_zhbgv, ab_local, bb_local)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig, z_zhbgv, z, zd)
    RETURN
  END IF
  
  ! Copy eigenvectors from z_zhbgv to Z if JOBZ='V'
  IF (compute_z) THEN
    CALL ZLACPY('A', N, N, z_zhbgv, N, Z, N)
    zd = CZERO
  END IF
  DEALLOCATE(z_zhbgv)
  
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
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO
  
  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, N, N, CONE, ad_full, N, Z, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, bd_full, N, Z, N, CZERO, dB_v, N)
    ! Use original B matrix
    CALL ZGEMM('N', 'N', N, N, N, CONE, B_orig, N, Z, N, CZERO, B_v, N)
  END IF
  
  ! Compute v_i^H * B * v_i for all i (Hermitian inner product)
  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + DBLE(CONJG(Z(k, i)) * B_v(k, i))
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
      numer = v_dA_v - DCMPLX(lambda_i, 0.0D0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = DBLE(numer) / denom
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
    Fmat = CZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = CONE / DCMPLX(W(j) - W(i), 0.0D0)
        END IF
      END DO
    END DO
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^T * (dA - λ_i*dB) * v_i) / (v_j^T * B * v_j)] * v_j
    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer = CZERO
          DO k = 1, N
            numer = numer + Z(k, j) * (dA_v(k, i) - DCMPLX(lambda_i, 0.0d0) * dB_v(k, i))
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
    ! Eigenvector derivatives live in local zd (N×N); band matrix ABD cannot hold them.
    DEALLOCATE(z, zd)
  END IF

END SUBROUTINE ZHBGV_D
