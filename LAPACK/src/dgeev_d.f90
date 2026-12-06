!  DGEEV_D: Forward-mode differentiated DGEEV (general nonsymmetric)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  general real nonsymmetric matrix using classical perturbation theory.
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
SUBROUTINE DGEEV_D(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, &
                   vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE
  ! Left and right eigenvector derivatives via Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: wr(*), wrd(*), wi(*), wid(*)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION :: work(*), workd(*)

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8   ! Tolerance for repeated eigenvalues
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10  ! Tolerance for defective detection

  ! Local Scalars
  INTEGER :: i, j, k, ii, jj, lwmin
  DOUBLE PRECISION :: uv_real, uv_imag, uv_mag
  DOUBLE PRECISION :: udav_real, udav_imag
  DOUBLE PRECISION :: diff_real, diff_imag, diff_mag
  DOUBLE PRECISION :: numer_real, numer_imag
  DOUBLE PRECISION :: coef_real, coef_imag, denom
  DOUBLE PRECISION :: dot_a, dot_b, dot_c, dot_d
  DOUBLE PRECISION :: nr_val, ni_val, nr2_val, ni2_val
  DOUBLE PRECISION :: den_r, den_i, den_sq, den2_r, den2_i, den2_sq
  DOUBLE PRECISION :: cr1, ci1, cr2, ci2
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  DOUBLE PRECISION, ALLOCATABLE :: dA_vr(:,:)   ! dA * VR
  DOUBLE PRECISION, ALLOCATABLE :: dAt_vl(:,:)  ! dA^T * VL
  DOUBLE PRECISION, ALLOCATABLE :: uv_r(:), uv_i(:)  ! u^H * v for each eigenvalue

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: DGEEV, LSAME, DGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    LWMIN = 1
  ELSE
    LWMIN = 4 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -19
    RETURN
  END IF

  ! Call DGEEV to get eigenvalues and BOTH eigenvectors (always need both for derivatives)
  CALL DGEEV('V', 'V', N, A, LDA, WR, WI, VL, LDVL, VR, LDVR, WORK, LWORK, INFO)

  IF (INFO /= 0) RETURN

  ! Allocate working arrays
  ALLOCATE(dA_vr(N, N))
  ALLOCATE(dAt_vl(N, N))
  ALLOCATE(uv_r(N), uv_i(N))

  ! Initialize derivatives to zero
  DO i = 1, N
    wrd( i) = DZERO
    wid( i) = DZERO
    DO j = 1, N
      vld(j, i) = DZERO
      vrd(j, i) = DZERO
    END DO
  END DO

  ! Compute dA * VR and dA^T * VL using DGEMM
  CALL DGEMM('N', 'N', N, N, N, 1.0D0, AD, LDA, VR, LDVR, 0.0D0, dA_vr, N)
  CALL DGEMM('T', 'N', N, N, N, 1.0D0, AD, LDA, VL, LDVL, 0.0D0, dAt_vl, N)

  ! Compute u_i^H * v_i for each eigenvalue and check for defectiveness
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      ! Complex conjugate pair at positions i and i+1
      ! u_i = VL(:,i) + i*VL(:,i+1)
      ! v_i = VR(:,i) + i*VR(:,i+1)
      ! u_i^H * v_i = (VL(:,i) - i*VL(:,i+1))^T * (VR(:,i) + i*VR(:,i+1))
      uv_real = DZERO
      uv_imag = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i) + VL(k,i+1)*VR(k,i+1)
        uv_imag = uv_imag + VL(k,i)*VR(k,i+1) - VL(k,i+1)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = uv_imag
      uv_r(i+1) = uv_real
      uv_i(i+1) = -uv_imag  ! Conjugate
      
      uv_mag = SQRT(uv_real**2 + uv_imag**2)
      IF (uv_mag < DEF_TOL) THEN
        INFO = -100
        DEALLOCATE(dA_vr, dAt_vl, uv_r, uv_i)
        RETURN
      END IF
      i = i + 2
    ELSE
      ! Real eigenvalue
      uv_real = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = DZERO
      
      IF (ABS(uv_real) < DEF_TOL) THEN
        INFO = -100
        DEALLOCATE(dA_vr, dAt_vl, uv_r, uv_i)
        RETURN
      END IF
      i = i + 1
    END IF
  END DO

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_real = WR(i) - WR(j)
      diff_imag = WI(i) - WI(j)
      diff_mag = SQRT(diff_real**2 + diff_imag**2)
      IF (diff_mag < EIG_TOL) THEN
        ! Skip pairs that are conjugates of each other
        IF (.NOT. (ABS(WI(i) + WI(j)) < EIG_TOL .AND. ABS(WR(i) - WR(j)) < EIG_TOL)) THEN
          INFO = -101
          DEALLOCATE(dA_vr, dAt_vl, uv_r, uv_i)
          RETURN
        END IF
      END IF
    END DO
  END DO

  ! Compute eigenvalue derivatives: dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      ! Complex eigenvalue pair
      ! u_i^H * (dA * v_i) where dA*v_i has real part dA_vr(:,i) and imag part dA_vr(:,i+1)
      udav_real = DZERO
      udav_imag = DZERO
      DO k = 1, N
        ! Real part: VL(:,i)^T * dA_vr(:,i) + VL(:,i+1)^T * dA_vr(:,i+1)
        udav_real = udav_real + VL(k,i)*dA_vr(k,i) + VL(k,i+1)*dA_vr(k,i+1)
        ! Imag part: VL(:,i)^T * dA_vr(:,i+1) - VL(:,i+1)^T * dA_vr(:,i)
        udav_imag = udav_imag + VL(k,i)*dA_vr(k,i+1) - VL(k,i+1)*dA_vr(k,i)
      END DO
      
      ! Complex division: (udav_real + i*udav_imag) / (uv_r(i) + i*uv_i(i))
      denom = uv_r(i)**2 + uv_i(i)**2
      wrd( i) = (udav_real*uv_r(i) + udav_imag*uv_i(i)) / denom
      wid( i) = (udav_imag*uv_r(i) - udav_real*uv_i(i)) / denom
      wrd( i+1) = wrd( i)
      wid( i+1) = -wid( i)
      
      i = i + 2
    ELSE
      ! Real eigenvalue
      udav_real = DZERO
      DO k = 1, N
        udav_real = udav_real + VL(k,i)*dA_vr(k,i)
      END DO
      wrd( i) = udav_real / uv_r(i)
      wid( i) = DZERO
      
      i = i + 1
    END IF
  END DO

  ! Right eigenvector derivatives: dv_i = Σ_{j≠i} coef_ij * v_j
  ! where coef_ij = (u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))
  ! Handles all eigenvalue types: real and complex conjugate pairs.

  IF (compute_vr) THEN
  ii = 1
  DO WHILE (ii <= N)
    IF (ABS(WI(ii)) < EIG_TOL) THEN
      ! ==== Real eigenvalue at ii ====
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          jj = jj + 1
          CYCLE
        END IF
        IF (ABS(WI(jj)) < EIG_TOL) THEN
          ! --- R-R: both real ---
          diff_real = WR(ii) - WR(jj)
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
          END DO
          coef_real = numer_real / (diff_real * uv_r(jj))
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real * VR(k,jj)
          END DO
          jj = jj + 1
        ELSE
          ! --- R-C: ii real, jj complex pair (jj, jj+1) ---
          ! u_jj^H * dA * v_ii = numer_real - i*numer_imag
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
            numer_imag = numer_imag + VL(k,jj+1)*dA_vr(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          diff_imag = -WI(jj)
          den_r = diff_real*uv_r(jj) - diff_imag*uv_i(jj)
          den_i = diff_real*uv_i(jj) + diff_imag*uv_r(jj)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (numer_real*den_r - numer_imag*den_i) / den_sq
          coef_imag = -(numer_imag*den_r + numer_real*den_i) / den_sq
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) &
              + 2.0D0*(coef_real*VR(k,jj) - coef_imag*VR(k,jj+1))
          END DO
          jj = jj + 2
        END IF
      END DO
      ii = ii + 1
    ELSE
      ! ==== Complex eigenvalue pair at (ii, ii+1) ====
      ! v_ii = VR(:,ii) + i*VR(:,ii+1)
      ! Result: VRD(:,ii) = Re(dv_ii), VRD(:,ii+1) = Im(dv_ii)
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          ! Self pair: skip jj=ii, include conjugate jj+1=ii+1
          ! u_{ii+1}^H = (VL(:,ii) + i*VL(:,ii+1))^T
          dot_a = DZERO; dot_b = DZERO
          dot_c = DZERO; dot_d = DZERO
          DO k = 1, N
            dot_a = dot_a + VL(k,ii)*dA_vr(k,ii)
            dot_b = dot_b + VL(k,ii)*dA_vr(k,ii+1)
            dot_c = dot_c + VL(k,ii+1)*dA_vr(k,ii)
            dot_d = dot_d + VL(k,ii+1)*dA_vr(k,ii+1)
          END DO
          nr_val = dot_a - dot_d
          ni_val = dot_b + dot_c
          ! Denominator: 2*i*WI(ii) * (uv_r(ii) - i*uv_i(ii))
          den_r = 2.0D0*WI(ii)*uv_i(ii)
          den_i = 2.0D0*WI(ii)*uv_r(ii)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (nr_val*den_r + ni_val*den_i) / den_sq
          coef_imag = (ni_val*den_r - nr_val*den_i) / den_sq
          ! c * v_{ii+1} = (c_r + i*c_i)(VR(:,ii) - i*VR(:,ii+1))
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) &
              + coef_real*VR(k,ii) + coef_imag*VR(k,ii+1)
            vrd(k, ii+1) = vrd(k, ii+1) &
              + coef_imag*VR(k,ii) - coef_real*VR(k,ii+1)
          END DO
          jj = jj + 2
          CYCLE
        END IF
        IF (ABS(WI(jj)) < EIG_TOL) THEN
          ! --- C-R: ii complex, jj real ---
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
            numer_imag = numer_imag + VL(k,jj)*dA_vr(k,ii+1)
          END DO
          diff_real = WR(ii) - WR(jj)
          den_r = diff_real * uv_r(jj)
          den_i = WI(ii) * uv_r(jj)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (numer_real*den_r + numer_imag*den_i) / den_sq
          coef_imag = (numer_imag*den_r - numer_real*den_i) / den_sq
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real * VR(k,jj)
            vrd(k, ii+1) = vrd(k, ii+1) + coef_imag * VR(k,jj)
          END DO
          jj = jj + 1
        ELSE
          ! --- C-C: ii complex, jj complex pair (not self) ---
          dot_a = DZERO; dot_b = DZERO
          dot_c = DZERO; dot_d = DZERO
          DO k = 1, N
            dot_a = dot_a + VL(k,jj)*dA_vr(k,ii)
            dot_b = dot_b + VL(k,jj)*dA_vr(k,ii+1)
            dot_c = dot_c + VL(k,jj+1)*dA_vr(k,ii)
            dot_d = dot_d + VL(k,jj+1)*dA_vr(k,ii+1)
          END DO
          diff_real = WR(ii) - WR(jj)
          ! Contribution from jj: numerator (a+d) + i*(b-c)
          nr_val = dot_a + dot_d
          ni_val = dot_b - dot_c
          diff_imag = WI(ii) - WI(jj)
          den_r = diff_real*uv_r(jj) - diff_imag*uv_i(jj)
          den_i = diff_real*uv_i(jj) + diff_imag*uv_r(jj)
          den_sq = den_r*den_r + den_i*den_i
          cr1 = (nr_val*den_r + ni_val*den_i) / den_sq
          ci1 = (ni_val*den_r - nr_val*den_i) / den_sq
          ! Contribution from jj+1: numerator (a-d) + i*(b+c)
          nr2_val = dot_a - dot_d
          ni2_val = dot_b + dot_c
          diff_imag = WI(ii) + WI(jj)
          den2_r = diff_real*uv_r(jj) + diff_imag*uv_i(jj)
          den2_i = -diff_real*uv_i(jj) + diff_imag*uv_r(jj)
          den2_sq = den2_r*den2_r + den2_i*den2_i
          cr2 = (nr2_val*den2_r + ni2_val*den2_i) / den2_sq
          ci2 = (ni2_val*den2_r - nr2_val*den2_i) / den2_sq
          ! c1*v_jj + c2*v_{jj+1}
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) &
              + (cr1+cr2)*VR(k,jj) + (-ci1+ci2)*VR(k,jj+1)
            vrd(k, ii+1) = vrd(k, ii+1) &
              + (ci1+ci2)*VR(k,jj) + (cr1-cr2)*VR(k,jj+1)
          END DO
          jj = jj + 2
        END IF
      END DO
      ii = ii + 2
    END IF
  END DO
  END IF

  ! Left eigenvector derivatives: du_i = Σ_{j≠i} coef_ij * u_j
  ! coef_ij = v_j^T dA^T u_i / (conj(λ_i - λ_j) * conj(u_j^H v_j))
  ! Uses dAt_vl = dA^T * VL, with VR for dot products and VL as basis.
  ! Denominators use conjugated eigenvalue differences and uv values
  ! (for real eigenvalues, conjugation is identity).

  IF (compute_vl) THEN
  ii = 1
  DO WHILE (ii <= N)
    IF (ABS(WI(ii)) < EIG_TOL) THEN
      ! ==== Real eigenvalue at ii ====
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          jj = jj + 1
          CYCLE
        END IF
        IF (ABS(WI(jj)) < EIG_TOL) THEN
          ! --- R-R: both real ---
          diff_real = WR(ii) - WR(jj)
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAt_vl(k,ii)
          END DO
          coef_real = numer_real / (diff_real * uv_r(jj))
          DO k = 1, N
            vld(k, ii) = vld(k, ii) + coef_real * VL(k,jj)
          END DO
          jj = jj + 1
        ELSE
          ! --- R-C: ii real, jj complex pair (jj, jj+1) ---
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAt_vl(k,ii)
            numer_imag = numer_imag + VR(k,jj+1)*dAt_vl(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          den_r = diff_real*uv_r(jj) + WI(jj)*uv_i(jj)
          den_i = WI(jj)*uv_r(jj) - diff_real*uv_i(jj)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (numer_real*den_r - numer_imag*den_i) / den_sq
          coef_imag = -(numer_imag*den_r + numer_real*den_i) / den_sq
          DO k = 1, N
            vld(k, ii) = vld(k, ii) &
              + 2.0D0*(coef_real*VL(k,jj) - coef_imag*VL(k,jj+1))
          END DO
          jj = jj + 2
        END IF
      END DO
      ii = ii + 1
    ELSE
      ! ==== Complex eigenvalue pair at (ii, ii+1) ====
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          ! Self pair: skip jj=ii, include conjugate jj+1=ii+1
          dot_a = DZERO; dot_b = DZERO
          dot_c = DZERO; dot_d = DZERO
          DO k = 1, N
            dot_a = dot_a + VR(k,ii)*dAt_vl(k,ii)
            dot_b = dot_b + VR(k,ii)*dAt_vl(k,ii+1)
            dot_c = dot_c + VR(k,ii+1)*dAt_vl(k,ii)
            dot_d = dot_d + VR(k,ii+1)*dAt_vl(k,ii+1)
          END DO
          nr_val = dot_a - dot_d
          ni_val = dot_b + dot_c
          den_r = 2.0D0*WI(ii)*uv_i(ii)
          den_i = -2.0D0*WI(ii)*uv_r(ii)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (nr_val*den_r + ni_val*den_i) / den_sq
          coef_imag = (ni_val*den_r - nr_val*den_i) / den_sq
          DO k = 1, N
            vld(k, ii) = vld(k, ii) &
              + coef_real*VL(k,ii) + coef_imag*VL(k,ii+1)
            vld(k, ii+1) = vld(k, ii+1) &
              + coef_imag*VL(k,ii) - coef_real*VL(k,ii+1)
          END DO
          jj = jj + 2
          CYCLE
        END IF
        IF (ABS(WI(jj)) < EIG_TOL) THEN
          ! --- C-R: ii complex, jj real ---
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAt_vl(k,ii)
            numer_imag = numer_imag + VR(k,jj)*dAt_vl(k,ii+1)
          END DO
          diff_real = WR(ii) - WR(jj)
          den_r = diff_real * uv_r(jj)
          den_i = -WI(ii) * uv_r(jj)
          den_sq = den_r*den_r + den_i*den_i
          coef_real = (numer_real*den_r + numer_imag*den_i) / den_sq
          coef_imag = (numer_imag*den_r - numer_real*den_i) / den_sq
          DO k = 1, N
            vld(k, ii) = vld(k, ii) + coef_real * VL(k,jj)
            vld(k, ii+1) = vld(k, ii+1) + coef_imag * VL(k,jj)
          END DO
          jj = jj + 1
        ELSE
          ! --- C-C: ii complex, jj complex pair (not self) ---
          dot_a = DZERO; dot_b = DZERO
          dot_c = DZERO; dot_d = DZERO
          DO k = 1, N
            dot_a = dot_a + VR(k,jj)*dAt_vl(k,ii)
            dot_b = dot_b + VR(k,jj)*dAt_vl(k,ii+1)
            dot_c = dot_c + VR(k,jj+1)*dAt_vl(k,ii)
            dot_d = dot_d + VR(k,jj+1)*dAt_vl(k,ii+1)
          END DO
          diff_real = WR(ii) - WR(jj)
          nr_val = dot_a + dot_d
          ni_val = dot_b - dot_c
          diff_imag = WI(ii) - WI(jj)
          den_r = diff_real*uv_r(jj) - diff_imag*uv_i(jj)
          den_i = -(diff_real*uv_i(jj) + diff_imag*uv_r(jj))
          den_sq = den_r*den_r + den_i*den_i
          cr1 = (nr_val*den_r + ni_val*den_i) / den_sq
          ci1 = (ni_val*den_r - nr_val*den_i) / den_sq
          nr2_val = dot_a - dot_d
          ni2_val = dot_b + dot_c
          diff_imag = WI(ii) + WI(jj)
          den2_r = diff_real*uv_r(jj) + diff_imag*uv_i(jj)
          den2_i = diff_real*uv_i(jj) - diff_imag*uv_r(jj)
          den2_sq = den2_r*den2_r + den2_i*den2_i
          cr2 = (nr2_val*den2_r + ni2_val*den2_i) / den2_sq
          ci2 = (ni2_val*den2_r - nr2_val*den2_i) / den2_sq
          DO k = 1, N
            vld(k, ii) = vld(k, ii) &
              + (cr1+cr2)*VL(k,jj) + (-ci1+ci2)*VL(k,jj+1)
            vld(k, ii+1) = vld(k, ii+1) &
              + (ci1+ci2)*VL(k,jj) + (cr1-cr2)*VL(k,jj+1)
          END DO
          jj = jj + 2
        END IF
      END DO
      ii = ii + 2
    END IF
  END DO
  END IF
  
  ! Zero out eigenvector derivatives user didn't request
  IF (.NOT. compute_vl) THEN
    DO j = 1, N
      DO i = 1, N
        vld(i, j) = DZERO
      END DO
    END DO
  END IF
  
  IF (.NOT. compute_vr) THEN
    DO j = 1, N
      DO i = 1, N
        vrd(i, j) = DZERO
      END DO
    END DO
  END IF

  DEALLOCATE(dA_vr, dAt_vl, uv_r, uv_i)

END SUBROUTINE DGEEV_D
