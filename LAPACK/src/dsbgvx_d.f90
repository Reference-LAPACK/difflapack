! DSBGVX_D: Derivative of DSBGVX (generalized symmetric banded eigenvalue problem)
! Uses Giles formula for generalized symmetric eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE DSBGVX_D(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, lwork, liwork, iwork, iworkd, ifail, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: itype, ldab, ldbb, ldz, lwork, liwork, n, kd, il, iu
  INTEGER, INTENT(OUT) :: m
  CHARACTER(LEN=1), INTENT(IN) :: range
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *)  ! On exit: eigenvectors if JOBZ='V' (full storage)
  DOUBLE PRECISION, INTENT(INOUT) :: abd(ldab, *)  ! On exit: eigenvector derivatives if JOBZ='V'
  DOUBLE PRECISION, INTENT(INOUT) :: bb(ldbb, *)
  DOUBLE PRECISION, INTENT(IN) :: bbd(ldbb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*), iworkd(*), ifail(*)
  
  ! Local: expand banded to full for derivative computation
  DOUBLE PRECISION, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: B_orig(:,:)  ! Save original B
  DOUBLE PRECISION, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: q_dsbgvx(:,:)  ! Q matrix for DSBGVX
  DOUBLE PRECISION, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)  ! Local copies of banded matrices
  
  ! Parameters
  DOUBLE PRECISION, PARAMETER :: SZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: SONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0d-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0d-10
  
  ! Local Scalars
  INTEGER :: i, j, k
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer, denom
  DOUBLE PRECISION :: diff_mag
  LOGICAL :: compute_z
  
  ! External
  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: DSBGVX, DGEMM, DHADAMARD, DLACPY
  
  compute_z = LSAME(jobz, 'V')
  
  ! Allocate full matrices
  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  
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
      DO i = MAX(1, j-KD), j
        a_full(i, j) = AB(KD+1+i-j, j)
        ad_full(i, j) = ABD(KD+1+i-j, j)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-KD), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
      END DO
    END DO
  ELSE
    ! Lower triangular banded storage
    ! For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n, j+KD)
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = a_full(i, j)  ! Symmetric
        ad_full(j, i) = ad_full(i, j)
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = b_full(i, j)  ! Symmetric
        bd_full(j, i) = bd_full(i, j)
      END DO
    END DO
  END IF
  
  ! Save original B matrix (DSBGVX modifies it)
  ALLOCATE(B_orig(N, N))
  CALL DLACPY('A', N, N, b_full, N, B_orig, N)
  
  ! Allocate Q matrix and local copies of banded matrices for DSBGVX
  ALLOCATE(q_dsbgvx(N, N), ab_local(LDAB, N), bb_local(LDBB, N))
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO
  
  ! Call DSBGVX to get eigenvalues and eigenvectors
  ! DSBGVX signature: (JOBZ, RANGE, UPLO, N, KA, KB, AB, LDAB, BB, LDBB, Q, LDQ, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  CALL DSBGVX(jobz, range, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, q_dsbgvx, N, &
              VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  DEALLOCATE(ab_local, bb_local, q_dsbgvx)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) DEALLOCATE(z_local, zd_local)
    RETURN
  END IF
  
  ! Copy eigenvectors from Z output to local storage
  IF (compute_z) THEN
    ALLOCATE(z_local(N, M), zd_local(N, M))
    CALL DLACPY('A', N, M, Z, LDZ, z_local, N)
    zd_local = SZERO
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
  
  ! Initialize derivatives to zero
  DO i = 1, M
    WD(i) = 0.0d0
    IF (compute_z) THEN
      DO j = 1, N
        zd_local(j, i) = SZERO
      END DO
    END IF
  END DO
  
  ! Compute dA * Z and dB * Z
  IF (compute_z) THEN
    CALL DGEMM('N', 'N', N, M, N, SONE, ad_full, N, z_local, N, SZERO, dA_v, N)
    CALL DGEMM('N', 'N', N, M, N, SONE, bd_full, N, z_local, N, SZERO, dB_v, N)
    ! Use original B matrix
    CALL DGEMM('N', 'N', N, M, N, SONE, B_orig, N, z_local, N, SZERO, B_v, N)
  END IF
  
  ! Compute v_i^T * B * v_i for all i
  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = 0.0d0
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + z_local(k, i) * B_v(k, i)
      END DO
      ! Check for near-defective case
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
        RETURN
      END IF
    END DO
    
    ! Compute eigenvalue derivatives
    DO i = 1, M
      lambda_i = W(i)
      
      ! v_i^T * dA * v_i
      v_dA_v = 0.0d0
      DO k = 1, N
        v_dA_v = v_dA_v + z_local(k, i) * dA_v(k, i)
      END DO
      
      ! v_i^T * dB * v_i
      v_dB_v = 0.0d0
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
    DO i = 1, M
      WD(i) = 0.0d0
    END DO
  END IF
  
  ! Compute eigenvector derivatives if requested
  IF (compute_z) THEN
    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    ALLOCATE(Fmat(M, M))
    Fmat = 0.0d0
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = SONE / (W(j) - W(i))
        END IF
      END DO
    END DO
    
    ! For eigenvector i: dv_i = Σ_{j≠i} [F(i,j) * (v_j^T * (dA - λ_i*dB) * v_i) / (v_j^T * B * v_j)] * v_j
    DO i = 1, M
      lambda_i = W(i)
      ! Initialize eigenvector derivative for this i
      zd_local(:, i) = SZERO
      DO j = 1, M
        IF (i /= j) THEN
          ! Compute v_j^T * (dA - λ_i*dB) * v_i
          numer = 0.0d0
          DO k = 1, N
            numer = numer + z_local(k, j) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          
          ! Coefficient for v_j
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / denom
            ! Add contribution: F(i,j) * numer * v_j
            DO k = 1, N
              zd_local(k, i) = zd_local(k, i) + Fmat(i, j) * numer * z_local(k, j)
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
    ! Copy eigenvector derivatives back to output arrays
    CALL DLACPY('A', N, M, zd_local, N, ZD, LDZ)
    DEALLOCATE(z_local, zd_local)
  END IF
  
END SUBROUTINE DSBGVX_D
