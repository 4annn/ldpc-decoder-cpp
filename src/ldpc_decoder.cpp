#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <time.h> 

/* ===================== 基本結構 ===================== */
typedef struct {
    int    num_blocks;
    int    max_iter;
    double snr_db;     // Eb/N0 (dB)
    long   seed;       // 亂數種子（負數）
    int    algorithm;  // 0=SPA, 1=MSA
} SimParam;

typedef struct { int k, n; uint8_t **P; } GMatrix;

typedef struct {
    int n, m, rho, gamma;
    int **check_conn;     // [m][rho]  check→var (0-based var index)
    int **var_conn;       // [n][deg]  var→check
    int **rev_c2v_idx;    // [m][rho]  (c,j) 在 var 端的位置 t
    int **rev_v2c_idx;    // [n][deg]  (v,t) 在 check 端的位置 j
    int *chk_deg;         // [m]
    int *var_deg;         // [n]
} HMatrix;

/* ===================== 讀一行 ===================== */
static int read_clean_line(FILE *fp, char *buf, size_t cap){
    while (fgets(buf, (int)cap, fp)) {
        size_t n = strlen(buf);
        while (n && (buf[n-1]=='\n'||buf[n-1]=='\r')) buf[--n]='\0';
        for (size_t i=0;i<n;i++) if (buf[i]=='#'){ buf[i]='\0'; break; }
        char *p=buf; while (isspace((unsigned char)*p)) ++p;
        if (*p=='\0') continue;
        if (p!=buf) memmove(buf,p,strlen(p)+1);
        n=strlen(buf); while (n&&isspace((unsigned char)buf[n-1])) buf[--n]='\0';
        if (buf[0]!='\0') return 1;
    }
    return 0;
}

/* ===================== 讀 Sim.txt ===================== */
int read_sim_file(const char *path, SimParam *sp){
    FILE *fp=fopen(path,"r"); if(!fp){perror("Sim.txt"); return 0;}
    char line[256];
    if (!read_clean_line(fp,line,sizeof(line))) return 0; sp->num_blocks=atoi(line);
    if (!read_clean_line(fp,line,sizeof(line))) return 0; sp->max_iter=atoi(line);
    if (!read_clean_line(fp,line,sizeof(line))) return 0; sp->snr_db=atof(line);
    if (!read_clean_line(fp,line,sizeof(line))) return 0; sp->seed=atol(line);
    if (!read_clean_line(fp,line,sizeof(line))) return 0; sp->algorithm=atoi(line);
    fclose(fp);
    printf("[Sim] blocks=%d, max_iter=%d, Eb/N0=%.2f dB, seed=%ld, algo=%d\n",
           sp->num_blocks, sp->max_iter, sp->snr_db, sp->seed, sp->algorithm);
    return 1;
}

/* ===================== 讀 G（只讀 P） ===================== */
int read_G_matrix(const char *filename, GMatrix *G){
    FILE *fp=fopen(filename,"r"); if(!fp){perror(filename); return 0;}
    int k=G->k, n_k=G->n-G->k;
    G->P=(uint8_t**)malloc(k*sizeof(uint8_t*));
    for(int i=0;i<k;i++) G->P[i]=(uint8_t*)calloc(n_k,1);

    char line[8192];
    for(int i=0;i<k;i++){
        if(!read_clean_line(fp,line,sizeof(line))){fprintf(stderr,"[G] 行數不足 @%d\n",i);break;}
        int col=0, seenI=0;
        for(char*p=line; *p; ++p){
            if(*p=='0'||*p=='1'){
                if (col < k) { /* 左半 I_k，跳過或驗證 */
                    seenI++;
                } else {       /* 右半 P 區塊 */
                    int idx = col - k;
                    if (idx < n_k) G->P[i][idx] = (*p - '0');
                }
                col++;
            }
        }
    }
    fclose(fp);
    printf("[G] loaded (P: %d×%d)\n",k,n_k);
    return 1;
}

/* ===================== 讀 H（前 1023 行） ===================== */
int read_H_matrix(const char *filename, HMatrix *H){
    FILE *fp=fopen(filename,"r"); if(!fp){perror(filename); return 0;}
    const int N=1023, M=1023, RHO=32;
    H->n=N; H->m=M; H->rho=RHO;

    H->check_conn=(int**)malloc(M*sizeof(int*));
    H->chk_deg   =(int*)  malloc(M*sizeof(int));
    H->var_deg   =(int*)  calloc(N,sizeof(int));

    char line[8192]; int m=0;
    while (fgets(line,sizeof(line),fp)) {
        if (m>=M) break;                   // 只讀 check→var 的 1023 行
        int vals[RHO], cnt=0;
        for(char*t=strtok(line," ,\t\r\n"); t && cnt<RHO; t=strtok(NULL," ,\t\r\n"))
            vals[cnt++] = atoi(t);
        if (cnt!=RHO) continue;            // 只接受剛好 32 個整數
        H->check_conn[m]=(int*)malloc(RHO*sizeof(int));
        H->chk_deg[m]=RHO;
        for (int j=0;j<RHO;j++){
            int v = vals[j]-1;             // 1-based → 0-based
            if (v<0 || v>=N){ fprintf(stderr,"[H] index OOR: %d at row %d\n", v+1, m+1); exit(1); }
            H->check_conn[m][j]=v;
            H->var_deg[v]++;
        }
        m++;
    }
    fclose(fp);
    if (m!=M){ fprintf(stderr,"[H] only %d valid rows (need %d)\n",m,M); return 0; }

    // 建 var_conn 與反向索引
    H->var_conn    =(int**)malloc(N*sizeof(int*));
    H->rev_c2v_idx =(int**)malloc(M*sizeof(int*));
    H->rev_v2c_idx =(int**)malloc(N*sizeof(int*));
    for(int c=0;c<M;c++) H->rev_c2v_idx[c]=(int*)malloc(H->chk_deg[c]*sizeof(int));
    for(int v=0;v<N;v++){
        H->var_conn[v]=(int*)malloc(H->var_deg[v]*sizeof(int));
        H->rev_v2c_idx[v]=(int*)malloc(H->var_deg[v]*sizeof(int));
    }
    int *fill=(int*)calloc(N,sizeof(int));
    for(int c=0;c<M;c++){
        for(int j=0;j<RHO;j++){
            int v=H->check_conn[c][j];
            int pos=fill[v]++;
            H->var_conn[v][pos]=c;
            H->rev_c2v_idx[c][j]=pos;
            H->rev_v2c_idx[v][pos]=j;
        }
    }
    free(fill);

    // gamma 範圍展示
    int gmin=999,gmax=0;
    for(int v=0;v<N;v++){ if(H->var_deg[v]<gmin) gmin=H->var_deg[v]; if(H->var_deg[v]>gmax) gmax=H->var_deg[v]; }
    H->gamma=gmax;
    printf("[H] loaded adjacency (m=%d,n=%d,rho=%d,gamma in [%d..%d])\n",H->m,H->n,H->rho,gmin,gmax);
    return 1;
}

/* ===================== u 產生、編碼、調變 ===================== */
void gen_u_recursion(size_t total, uint8_t *out){
    uint8_t s[6]={1,0,0,0,0,0};
    for(size_t i=0;i<total;i++){
        out[i]=s[0];
        uint8_t next = s[1]^s[0];
        s[0]=s[1]; s[1]=s[2]; s[2]=s[3]; s[3]=s[4]; s[4]=s[5]; s[5]=next;
    }
}
void encode_systematic(const uint8_t *u,const GMatrix *G,uint8_t *c){
    int k=G->k, n=G->n, n_k=n-k;
    for(int i=0;i<k;i++) c[i]=u[i];
    for(int j=0;j<n_k;j++){
        uint8_t s=0; for(int i=0;i<k;i++) if(G->P[i][j]) s^=u[i];
        c[k+j]=s;
    }
}
void modulate_bpsk(const uint8_t *c,double *x,int n){
    for(int i=0;i<n;i++) x[i]=(c[i]==0)?+1.0:-1.0;
}

/* ===================== AWGN（ran1 + Box-Muller） ===================== */
#define IA 16807
#define IM 2147483647
#define AM (1.0/IM)
#define IQ 127773
#define IR 2836
#define NTAB 32
#define NDIV (1+(IM-1)/NTAB)
#define RNMX (1.0-1.2e-7)
double ran1(long *idum){
    int j; long k; static long iy=0; static long iv[NTAB]; double temp;
    if(*idum<=0 || !iy){
        if(-(*idum)<1)*idum=1; else *idum=-(*idum);
        for(j=NTAB+7;j>=0;j--){
            k=(*idum)/IQ; *idum=IA*(*idum-k*IQ)-IR*k; if(*idum<0)*idum+=IM; if(j<NTAB) iv[j]=*idum;
        } iy=iv[0];
    }
    k=(*idum)/IQ; *idum=IA*(*idum-k*IQ)-IR*k; if(*idum<0)*idum+=IM;
    j=iy/NDIV; iy=iv[j]; iv[j]=*idum; temp=AM*iy; return (temp>RNMX)?RNMX:temp;
}
void normal2(double *n1,double *n2,double sigma,long *idum){
    double x1,x2,s; do{ x1=2.0*ran1(idum)-1.0; x2=2.0*ran1(idum)-1.0; s=x1*x1+x2*x2; }while(s>=1.0 || s==0.0);
    double f=sigma*sqrt(-2.0*log(s)/s); *n1=x1*f; *n2=x2*f;
}
double ebn0_to_sigma2(double rate,double ebn0_db){ double lin=pow(10.0,ebn0_db/10.0); return 1.0/(2.0*rate*lin); }
void add_awgn(const double *x,double *y,int n,double ebn0_db,double rate,long seed){
    double s2=ebn0_to_sigma2(rate,ebn0_db), sig=sqrt(s2);
    static int printed=0; if(!printed++) printf("[AWGN] rate=%.6f Eb/N0=%.2f dB σ²=%.3e\n",rate,ebn0_db,s2);
    long idum=seed;
    for(int i=0;i<n;i+=2){ double n1,n2; normal2(&n1,&n2,sig,&idum); y[i]=x[i]+n1; if(i+1<n) y[i+1]=x[i+1]+n2; }
}

/* ===================== SPA ===================== */
int ldpc_decode_spa(const HMatrix *H,const double *y,double sigma2,int max_iter,
                    uint8_t *c_hat){
    const int n=H->n, m=H->m;
    double *Lch=(double*)malloc(n*sizeof(double));
    double **Lv2c=(double**)malloc(n*sizeof(double*));
    double **Lc2v=(double**)malloc(m*sizeof(double*));

    for(int v=0;v<n;v++){
        Lch[v]=2.0*y[v]/sigma2;
        Lv2c[v]=(double*)malloc(H->var_deg[v]*sizeof(double));
        for(int t=0;t<H->var_deg[v];t++) Lv2c[v][t]=Lch[v];
    }
    for(int c=0;c<m;c++) Lc2v[c]=(double*)calloc(H->chk_deg[c],sizeof(double));

    uint8_t *prev=(uint8_t*)malloc(n); for(int i=0;i<n;i++) prev[i]=2; // 2=未定義
    int stable_count=0, it;

    for(it=1; it<=max_iter; it++){
        // Check node update (SPA)
        for(int c=0;c<m;c++){
            for(int j=0;j<H->chk_deg[c];j++){
                double prod=1.0;
                for(int k=0;k<H->chk_deg[c];k++){
                    if(k==j) continue;
                    int v2=H->check_conn[c][k];
                    int t2=H->rev_c2v_idx[c][k];
                    prod *= tanh(0.5*Lv2c[v2][t2]);
                }
                if (prod >  0.999999) prod =  0.999999;
                if (prod < -0.999999) prod = -0.999999;
                Lc2v[c][j]=2.0*atanh(prod);
            }
        }
        // Variable node update
        for(int v=0;v<n;v++){
            for(int t=0;t<H->var_deg[v];t++){
                double sum=Lch[v];
                for(int k=0;k<H->var_deg[v];k++){
                    if(k==t) continue;
                    int c2=H->var_conn[v][k];
                    int j2=H->rev_v2c_idx[v][k];
                    sum += Lc2v[c2][j2];
                }
                Lv2c[v][t]=sum;
            }
        }
        // Decision & stability 
        int changed=0;
        for(int v=0;v<n;v++){
            double L=Lch[v];
            for(int t=0;t<H->var_deg[v];t++){
                int c2=H->var_conn[v][t];
                int j2=H->rev_v2c_idx[v][t];
                L += Lc2v[c2][j2];
            }
            uint8_t bit=(L<0);
            c_hat[v]=bit;
            if (prev[v]!=bit){ changed=1; prev[v]=bit; }
        }
        if(!changed){ // 本回合完全穩定
            if(++stable_count>=2) break;   // 連續 2 次不變就提早停
        }else{
            stable_count=0;
        }
    }

    for(int v=0;v<n;v++) free(Lv2c[v]);
    for(int c=0;c<m;c++) free(Lc2v[c]);
    free(Lv2c); free(Lc2v); free(Lch); free(prev);
    return it;
}

/* ===================== MSA ===================== */
int ldpc_decode_msa(const HMatrix *H,const double *y,double sigma2,int max_iter,
                    uint8_t *c_hat){
    const int n=H->n, m=H->m;
    double *Lch=(double*)malloc(n*sizeof(double));
    double **Lv2c=(double**)malloc(n*sizeof(double*));
    double **Lc2v=(double**)malloc(m*sizeof(double*));

    for(int v=0;v<n;v++){
        Lch[v]=2.0*y[v]/sigma2;
        Lv2c[v]=(double*)malloc(H->var_deg[v]*sizeof(double));
        for(int t=0;t<H->var_deg[v];t++) Lv2c[v][t]=Lch[v];
    }
    for(int c=0;c<m;c++) Lc2v[c]=(double*)calloc(H->chk_deg[c],sizeof(double));

    uint8_t *prev=(uint8_t*)malloc(n); for(int i=0;i<n;i++) prev[i]=2;
    int stable_count=0, it;

    for(it=1; it<=max_iter; it++){
        // Check node update (Min-Sum)
        for(int c=0;c<m;c++){
            for(int j=0;j<H->chk_deg[c];j++){
                double min_val=1e9;
                int sign=1;
                for(int k=0;k<H->chk_deg[c];k++){
                    if(k==j) continue;
                    int v2=H->check_conn[c][k];
                    int t2=H->rev_c2v_idx[c][k];
                    double msg=Lv2c[v2][t2];
                    sign *= (msg<0)?-1:1;
                    double a=fabs(msg);
                    if(a<min_val) min_val=a;
                }
                Lc2v[c][j]=sign*min_val; 
            }
        }
        // Variable node update（與 SPA 相同）
        for(int v=0;v<n;v++){
            for(int t=0;t<H->var_deg[v];t++){
                double sum=Lch[v];
                for(int k=0;k<H->var_deg[v];k++){
                    if(k==t) continue;
                    int c2=H->var_conn[v][k];
                    int j2=H->rev_v2c_idx[v][k];
                    sum += Lc2v[c2][j2];
                }
                Lv2c[v][t]=sum;
            }
        }
        // Decision & stability early-stop
        int changed=0;
        for(int v=0;v<n;v++){
            double L=Lch[v];
            for(int t=0;t<H->var_deg[v];t++){
                int c2=H->var_conn[v][t];
                int j2=H->rev_v2c_idx[v][t];
                L += Lc2v[c2][j2];
            }
            uint8_t bit=(L<0);
            c_hat[v]=bit;
            if (prev[v]!=bit){ changed=1; prev[v]=bit; }
        }
        if(!changed){ if(++stable_count>=2) break; }
        else stable_count=0;
    }

    for(int v=0;v<n;v++) free(Lv2c[v]);
    for(int c=0;c<m;c++) free(Lc2v[c]);
    free(Lv2c); free(Lc2v); free(Lch); free(prev);
    return it;
}

/* ===================== 主程式：統計 BER/BLER ===================== */
int main(){
    clock_t start, end;          //  開始與結束時間
    double cpu_time_used;        //  執行時間（秒）
    start = clock();             //  計時開始

    SimParam sp; if(!read_sim_file("Sim.txt",&sp)) return 1;
    const int k=781, n=1023; const double rate=(double)k/n;

    // 讀檔
    GMatrix G={.k=k,.n=n}; if(!read_G_matrix("ldpc_G_1023.txt",&G)) return 1;
    HMatrix H; if(!read_H_matrix("ldpc_H_1023.txt",&H)) return 1;

    // 配置緩衝
    uint8_t *u=(uint8_t*)malloc(k);
    uint8_t *c=(uint8_t*)malloc(n);
    uint8_t *c_hat=(uint8_t*)malloc(n);
    uint8_t *u_hat=(uint8_t*)malloc(k);
    double  *x=(double*)malloc(n*sizeof(double));
    double  *y=(double*)malloc(n*sizeof(double));

    const int stop_err_blocks = 100; // 累積 100 個錯誤區塊就停
    long long sum_info_err=0, sum_code_err=0, err_blocks=0;
    long long blocks_done=0;

    const double sigma2 = ebn0_to_sigma2(rate, sp.snr_db);

    while (blocks_done < sp.num_blocks && err_blocks < stop_err_blocks){
    gen_u_recursion(k,u);
    encode_systematic(u,&G,c);
    modulate_bpsk(c,x,n);
    add_awgn(x,y,n,sp.snr_db,rate,sp.seed - (long)blocks_done);

    int it = (sp.algorithm==0)
           ? ldpc_decode_spa(&H,y,sigma2,sp.max_iter,c_hat)
           : ldpc_decode_msa(&H,y,sigma2,sp.max_iter,c_hat);

    for(int i=0;i<k;i++) u_hat[i]=c_hat[i];

    int info_err=0, code_err=0;
    for(int i=0;i<k;i++) if(u[i]!=u_hat[i]) info_err++;
    for(int i=0;i<n;i++) if(c[i]!=c_hat[i]) code_err++;
    sum_info_err += info_err;
    sum_code_err += code_err;
    if(info_err>0) err_blocks++;

    if(blocks_done<3 || (blocks_done+1)%50==0){
        printf("[Block %lld] \n",
               blocks_done+1);
    }

 
    // 達到錯誤門檻時，印出目前的 block 與 bit 數
    if (err_blocks == stop_err_blocks) {
        long long decoded_bits = (blocks_done + 1) * k;   
        printf("\n[Stop condition] Reached %d error blocks after decoding %lld blocks (%lld decoded info bits)\n",
           stop_err_blocks, blocks_done + 1, decoded_bits);
    }


    blocks_done++;
}


    double BER_info = (double)sum_info_err / (k * (double)blocks_done);
    double BER_code = (double)sum_code_err / (n * (double)blocks_done);
    double BLER     = (double)err_blocks / (double)blocks_done;

    printf("\n=== Result @ Eb/N0=%.2f dB (%s, stop@%d error blocks) ===\n",
           sp.snr_db, (sp.algorithm==0?"SPA":"MSA"), stop_err_blocks);
    printf("Total blocks simulated = %lld\n", blocks_done);
    
    printf("BER      = %.3e\n", BER_info);
    printf("BLER     = %.3e\n", BLER);

    // 釋放
    for(int i=0;i<G.k;i++) free(G.P[i]); free(G.P);
    for(int cidx=0;cidx<H.m;cidx++) free(H.check_conn[cidx]); free(H.check_conn);
    for(int vidx=0;vidx<H.n;vidx++) free(H.var_conn[vidx]);   free(H.var_conn);
    for(int cidx=0;cidx<H.m;cidx++) free(H.rev_c2v_idx[cidx]); free(H.rev_c2v_idx);
    for(int vidx=0;vidx<H.n;vidx++) free(H.rev_v2c_idx[vidx]); free(H.rev_v2c_idx);
    free(H.chk_deg); free(H.var_deg);
    free(u); free(c); free(c_hat); free(u_hat); free(x); free(y);

    end = clock();   //  計時結束
    cpu_time_used = ((double)(end - start)) / CLOCKS_PER_SEC;
    printf("\nRunning time: %.3f sec\n", cpu_time_used);
    
    return 0;
}