!  ZGEEV_D: Forward-mode differentiated ZGEEV (general complex nonsymmetric)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  general complex nonsymmetric matrix using classical perturbation theory.
!
!  Formula (for distinct eigenvalues):
!    dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
!    dv_i = Σ_{j≠i} [(u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))] * v_j
!
!  Where u_i are left eigenvectors and v_i are right eigenvectors.
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -100: Near-defective matrix detected (|u_i^H * v_i| < tol)
!    INFO = -101: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE ZGEEV_D(jobvl, jobvr, n, a, ad, lda, w, wd, vl, vld, ldvl, &
                   vr, vrd, ldvr, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  ! Left and right eigenvector derivatives via Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8   ! Tolerance for repeated eigenvalues
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10  ! Tolerance for defective detection

  ! Local Scalars
  INTEGER :: i, j, k, lwmin
  COMPLEX*16 :: uv, udav, diff, numer, coef
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  COMPLEX*16, ALLOCATABLE :: dA_vr(:,:)   ! dA * VR
  COMPLEX*16, ALLOCATABLE :: dAh_vl(:,:)  ! dA^H * VL
  COMPLEX*16, ALLOCATABLE :: uv_vec(:)    ! u_i^H * v_i for each eigenvalue

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: ZGEEV, LSAME, ZGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    LWMIN = 1
  ELSE
    LWMIN = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -17
    RETURN
  END IF

  ! Call ZGEEV to get eigenvalues and BOTH eigenvectors (always need both for derivatives)
  CALL ZGEEV('V', 'V', N, A, LDA, W, VL, LDVL, VR, LDVR, WORK, LWORK, RWORK, INFO)

  IF (INFO /= 0) RETURN

  ! Allocate working arrays
  ALLOCATE(dA_vr(N, N))
  ALLOCATE(dAh_vl(N, N))
  ALLOCATE(uv_vec(N))

  ! Initialize derivatives to zero
  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vld(j, i) = CZERO
      vrd(j, i) = CZERO
    END DO
  END DO

  ! Compute dA * VR and dA^H * VL using ZGEMM
  CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VR, LDVR, CZERO, dA_vr, N)
  CALL ZGEMM('C', 'N', N, N, N, CONE, AD, LDA, VL, LDVL, CZERO, dAh_vl, N)

  ! Compute u_i^H * v_i for each eigenvalue and check for defectiveness
  DO i = 1, N
    uv = CZERO
    DO k = 1, N
      uv = uv + CONJG(VL(k,i)) * VR(k,i)
    END DO
    uv_vec(i) = uv
    
    IF (ABS(uv) < DEF_TOL) THEN
      INFO = -100
      DEALLOCATE(dA_vr, dAh_vl, uv_vec)
      RETURN
    END IF
  END DO

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff = W(i) - W(j)
      IF (ABS(diff) < EIG_TOL) THEN
        INFO = -101
        DEALLOCATE(dA_vr, dAh_vl, uv_vec)
        RETURN
      END IF
    END DO
  END DO

  ! Compute eigenvalue derivatives: dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
  DO i = 1, N
    udav = CZERO
    DO k = 1, N
      udav = udav + CONJG(VL(k,i)) * dA_vr(k,i)
    END DO
    WD(i) = udav / uv_vec(i)
  END DO

  ! Eigenvector derivatives: dv_i = Σ_{j≠i} coef_ij * v_j
  ! where coef_ij = (u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))
  
  DO i = 1, N
    DO j = 1, N
      IF (j /= i) THEN
        diff = W(i) - W(j)
        
        ! u_j^H * dA * v_i
        numer = CZERO
        DO k = 1, N
          numer = numer + CONJG(VL(k,j)) * dA_vr(k,i)
        END DO
        
        ! Coefficient
        coef = numer / (diff * uv_vec(j))
        
        ! Add contribution: VRD(:,i) += coef * VR(:,j)
        DO k = 1, N
          vrd(k, i) = vrd(k, i) + coef * VR(k,j)
        END DO
      END IF
    END DO
  END DO

  ! Left eigenvector derivatives:
  ! du_i = Σ_{j≠i} [(v_j^H * dA^H * u_i) / (conj(λ_i - λ_j) * conj(u_j^H * v_j))] * u_j
  IF (compute_vl) THEN
    DO i = 1, N
      DO j = 1, N
        IF (j /= i) THEN
          diff = CONJG(W(i) - W(j))

          numer = CZERO
          DO k = 1, N
            numer = numer + CONJG(VR(k,j)) * dAh_vl(k,i)
          END DO

          coef = numer / (diff * CONJG(uv_vec(j)))

          DO k = 1, N
            vld(k, i) = vld(k, i) + coef * VL(k,j)
          END DO
        END IF
      END DO
    END DO
  END IF
  
  ! Zero out eigenvectors user didn't request
  IF (.NOT. compute_vl) THEN
    DO j = 1, N
      DO i = 1, N
        vld(i, j) = CZERO
      END DO
    END DO
  END IF
  
  IF (.NOT. compute_vr) THEN
    DO j = 1, N
      DO i = 1, N
        vrd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(dA_vr, dAh_vl, uv_vec)

END SUBROUTINE ZGEEV_D








