/* PC-91522. Independent enumeration implementing the ordered-tree
   definition in Q. Qian, Physics Commons #15573. No external C code.
   Build with clang -O3 counts.c -o counts. Run: counts 28 > counts.tsv
   The program returns a nonzero status if any size bound fails. */
extern int printf(const char *, ...);
extern int atoi(const char *);
extern int fflush(void *);
extern void exit(int);
typedef unsigned long long U;
typedef unsigned __int128 V;
typedef unsigned int Word;
enum { CAP = 41000000 };
static U pool[CAP], hist[65][65][33][36];
static int offset[35], used, limit, width;
static void admit(Word seed, int zeros) {
    int l=0, r=0;
    V frontier=(V)1 << width;
    V chain=seed;
    int ones=__builtin_popcount(seed);
    if (zeros > 35 || !ones) exit(10);
    for(int t=0; chain; ++t) {
        if (t>=2*width) exit(11);
        int first=(U)chain ? __builtin_ctzll((U)chain) : 64+__builtin_ctzll((U)(chain>>64));
        if (l<t-first) l=t-first;
        if (chain>=frontier) { ++r; frontier<<=1; }
        V persist = ((chain << 2) | chain) & (chain << 3);
        V newborn = ((chain << 3) & (chain << 1)) & ~chain;
        chain = (persist >> 3) | newborn;
    }
    ++hist[l][r][ones][zeros];
    if (width<=limit-5 && (l || r)) {
        if(used==CAP || r>63 || l>63) exit(12);
        pool[used++] = ((U)zeros<<44) | ((U)l<<38) | ((U)r<<32) | seed;
    }
}
static void build(Word x, int freeSites, int zeros) {
    if(!freeSites) {admit(x,zeros);return;}
    for(int d=1;d<=3 && d<=freeSites;++d)
        build((x<<d)|1u,freeSites-d,zeros+d-1);
}
int main(int argc,char **argv) {
    if(argc!=2) return 1;
    limit=atoi(argv[1]);
    if(limit<1 || limit>32) return 2;
    for(width=1;width<=limit;++width) {
        offset[width]=used;
        build(1u,width-1,3);
        for(int j=2;j+5<=width;++j) {
            for(int k=2;k+j+3<=width;++k) {
                int d=width-k-j-2;
                if (d>=2*j || d>=2*k) continue;
                int extra=d<4 ? d-1 : 3;
                for(int a=offset[j];a<offset[j+1];++a) {
                    U u=pool[a];
                    if(((u>>32)&63)<(U)d) continue;
                    for(int b=offset[k];b<offset[k+1];++b) {
                        U v=pool[b];
                        if(((v>>38)&63)<(U)d) continue;
                        admit((Word)u | ((Word)v << (width-k)),(u>>44)+(v>>44)+extra);
                    }
                }
            }
        }
        for(int a=0;a<2*width;++a) for(int b=0;b<2*width;++b)
            for(int k=1;k<=width;++k) for(int z=3;z<=width+2;++z) {
                U q=hist[a][b][k][z];
                if (!q) continue;
                printf("%d %d %d %d %d %llu\n",width,a,b,k,z,q);
                hist[a][b][k][z]=0;
            }
        fflush((void*)0);
    }
    return 0;
}
