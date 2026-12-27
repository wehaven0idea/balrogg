// rawz: lossless raw-frame compressor core, one sample per clock, band interleaved by line, 14-bit samples.
// Feed-forward: nothing in the pixel path waits for its own result. Software supplies weights and tables per 64-line
// strip and reads back statistics (two banks: strip k statistics -> strip k+2 parameters).
// AW: log2 of bands*width held in the line memory. BW: log2 of bands. Lines up to 4096 samples.
`default_nettype none
module rawz_dly #(parameter W=1,N=1)(input wire clk,input wire ce,input wire [W-1:0] d,output wire [W-1:0] q);
  reg [W-1:0] r[0:N-1]; integer i;
  always @(posedge clk) if(ce) begin r[0]<=d; for(i=1;i<N;i=i+1) r[i]<=r[i-1]; end
  assign q=r[N-1];
endmodule

module rawz_mul #(parameter A=20,B=9)(input wire clk,input wire ce,input wire signed [A-1:0] a,input wire signed [B-1:0] b,output wire signed [A+B-1:0] p);
`ifdef RAWZ_NOMUL // timing study only: registers in place of the multipliers
  reg [A+B-1:0] m,q; always @(posedge clk) if(ce) begin m<={a,b}; q<={m[0],m[A+B-1:1]}; end assign p=q;
`elsif RAWZ_LUTMUL
  localparam H=B/2; wire signed [H:0] bl={1'b0,b[H-1:0]}; wire signed [B-H-1:0] bh=b[B-1:H]; reg signed [A+H:0] l; reg signed [A+B-H-1:0] h; reg signed [A+B-1:0] q;
  always @(posedge clk) if(ce) begin l<=a*bl; h<=a*bh; q<=$signed({h,{H{1'b0}}})+l; end assign p=q;
`else
  (* use_dsp="yes" *) reg signed [A+B-1:0] m,q; always @(posedge clk) if(ce) begin m<=a*b; q<=m; end assign p=q;
`endif
endmodule

module rawz #(parameter AW=14,BW=2)(
  input wire clk, input wire rst,
  input wire start,                          // pulse: begin a frame with the configuration below
  input wire [12:0] cfg_w,                   // samples per line (4..4096)
  input wire [BW:0] cfg_z,                   // bands
  input wire [15:0] cfg_h,                   // lines
  input wire [3:0] cfg_d,                    // bits per sample (8..14)
  input wire [7:0] cfg_cr,                   // detector steps restart every cfg_cr strips
  input wire s_valid, output wire s_ready, input wire [13:0] s_data,
  output wire m_valid, input wire m_ready, output wire [31:0] m_data, output wire m_last, // m_last: end of strip
  // parameters: p_addr = {bank, tab, band, sel}; tab=0: sel={tile[2:0],index[2:0]}, 9-bit weight; tab=1: sel={0,context[4:0]}, 7 bits
  input wire p_we, input wire [BW+7:0] p_addr, input wire [8:0] p_data,
  input wire p_commit,                       // pulse: parameters of one more strip are in place
  // statistics: q_addr = {bank, band, tile, index}; read data two clocks after q_rd, entry is cleared
  input wire q_rd, input wire [BW+8:0] q_addr, output wire [31:0] q_data,
  output reg [10:0] q_strips,                // strips whose statistics are complete
  output reg busy);

  // ------------------------------------------------------------------ input, position
  reg [12:0] x; reg [BW-1:0] z; reg [5:0] rl; reg [15:0] y; reg [10:0] sn; reg [7:0] crc; reg [AW-1:0] ad; reg [5:0] pk;
  reg [12:0] wm2; reg [BW:0] zm1; reg [15:0] hm2; reg [7:0] crm1; reg lastx,lastz,lasty; reg run,flush; reg [5:0] fc; reg [10:0] pc; reg have;
  reg afull; wire sop=(x==0)&&(z==0)&&(rl==0); reg sopr;
  assign s_ready=run&&!afull&&(!sopr||have);
  wire acc=s_valid&&s_ready; wire fsh=flush&&!afull;
  reg ce;
  // stage 0
  reg v0,x00,x10,l0,f00,f10,cz0,sb0,fs0,pk0,ok0; reg [13:0] d0; reg [AW-1:0] a0; reg [BW-1:0] z0; reg [2:0] t0;
  wire endx=lastx, endz=lastx&&lastz, endy=endz&&lasty;
  wire [12:0] xn=endx?13'd0:x+1'b1; wire [BW-1:0] zn=endx?(lastz?{BW{1'b0}}:z+1'b1):z;
  always @(posedge clk) begin
    ce<=acc|fsh;
    if(acc) begin
      d0<=s_data; v0<=1; x00<=x==0; x10<=x==1; l0<=lastx; f00<=rl==0; f10<=rl==1; ok0<=|rl[5:1]; cz0<=rl==0&&crc==0; sb0<=sn[0]; fs0<=sopr&&sn!=0;
      a0<=ad; z0<=z; t0<=x[11:9]; pk0<=pk==36; pk<=pk==36?6'd0:pk+1'b1;
      x<=xn; lastx<=x==wm2; z<=zn; lastz<=zn==zm1; ad<=endz?{AW{1'b0}}:ad+1'b1; sopr<=endz&&rl==63;
      if(endz) begin rl<=rl+1'b1; y<=y+1'b1; lasty<=y==hm2; if(rl==63) begin sn<=sn+1'b1; crc<=(crc==crm1) ? 8'd0:crc+1'b1; end end
      if(endy) begin run<=0; flush<=1; fc<=0; end
    end else if(fsh) begin v0<=0; pk0<=0; fs0<=fc==0; fc<=fc+1'b1; if(fc==63) begin flush<=0; busy<=0; end end
    if(p_commit) pc<=pc+1'b1;
    have<=pc>sn&&!(acc&&endz);
    if(start) begin
      x<=0;z<=0;rl<=0;y<=0;sn<=0;crc<=0;ad<=0;pk<=0;pc<=0;have<=0;sopr<=1;run<=1;busy<=1;wm2<=cfg_w-13'd2;zm1<=cfg_z-1'b1;hm2<=cfg_h-16'd2;crm1<=cfg_cr-8'd1;
      lastx<=0;lastz<=cfg_z==1;lasty<=cfg_h==1;
    end
    if(rst) begin run<=0;flush<=0;busy<=0;ce<=0;v0<=0;fs0<=0;pk0<=0;pc<=0; end
  end

  // ------------------------------------------------------------------ control bits carried along
  reg [28:0] v,xz,xo,xl,f0,f1,cz,sb,fs,pkp,ok; reg [BW-1:0] zp[1:28]; reg [2:0] tp[1:28]; integer i;
  always @(posedge clk) begin
    if(ce) begin
      v<={v[27:0],v0};fs<={fs[27:0],fs0};pkp<={pkp[27:0],pk0};
      xz<={xz[27:0],x00};xo<={xo[27:0],x10};xl<={xl[27:0],l0};f0<={f0[27:0],f00};f1<={f1[27:0],f10};cz<={cz[27:0],cz0};sb<={sb[27:0],sb0};ok<={ok[27:0],ok0};
      zp[1]<=z0;tp[1]<=t0;for(i=2;i<29;i=i+1) begin zp[i]<=zp[i-1];tp[i]<=tp[i-1]; end
    end
    if(rst) begin v<=0;fs<=0;pkp<=0; end
  end                                        // bit n of these belongs to stage n+1

  // ------------------------------------------------------------------ line memory: {above, above-above, detector step, error above}
  (* ram_style="block" *) reg [53:0] lm[0:(1<<AW)-1]; reg [53:0] m1,m2; wire [AW-1:0] a14; reg [53:0] wd;
  wire [13:0] v14,n14; wire signed [15:0] c14; reg [9:0] e14;
  always @(posedge clk) if(ce) begin m1<=lm[a0]; m2<=m1; end
  always @(posedge clk) if(ce&&v[13]) lm[a14]<={v14,n14,c14,e14};
  rawz_dly #(AW,14) da(clk,ce,a0,a14);

  // ------------------------------------------------------------------ stages 1..6: samples and neighbours
  reg [13:0] v1,v2,v3,v4,v5,v6,n3,n4,n5,nn3,nn4,nn5; reg signed [15:0] c3,c4; reg signed [10:0] g3,g4,g5; reg [9:0] e3,e4,e5;
  wire signed [15:0] cm=$signed(m2[25:10]); wire signed [16:0] cr=cm+17'sd32;
  always @(posedge clk) if(ce) begin
    v1<=d0;v2<=v1;v3<=v2;v4<=v3;v5<=v4;v6<=v5;
    n3<=m2[53:40];n4<=n3;n5<=n4;nn3<=m2[39:26];nn4<=nn3;nn5<=nn4;e3<=m2[9:0];e4<=e3;e5<=e4;
    c3<=cz[1]?16'sd0:cm;c4<=c3;g3<=(cz[1]||xz[1])?11'sd0:cr[16:6];g4<=g3;g5<=g4;
  end
  function signed [19:0] up3(input [13:0] a); up3={3'd0,a,3'd0}; endfunction
  wire [13:0] mid=14'd1<<(cfg_d-1'b1);
  wire [13:0] wsel=xz[3]?(f0[3]?mid:n4):v5, wwsel=xz[3]?wsel:(xo[3]?v5:v6), nesel=xl[3]?n4:n3, nwsel=xz[3]?n4:n5;
  reg signed [19:0] A_wd,A_ne,A_nw,A_ww,A_w; reg [11:0] A_a; reg [9:0] A_e0; reg signed [14:0] A_dv; reg signed [15:0] A_c;
  reg signed [19:0] B0,B1,B2,B3,B4,Bb; reg [12:0] B_a; reg signed [24:0] B_t; reg signed [15:0] B_c,C_c,D_c; reg signed [19:0] C_n;
  wire signed [20:0] avg=up3(n5)+A_wd;
  wire signed [24:0] dv9={{1{A_dv[14]}},A_dv,9'b0};
  always @(posedge clk) if(ce) begin
    A_wd<=up3(wsel)+g4; A_ne<=up3(nesel)-(xl[3]?11'sd0:g3); A_nw<=up3(nwsel)+g4; A_ww<=up3(wwsel)+(xz[3]?11'sd0:g5); A_w<=up3(wsel);
    A_a<=f0[3]?12'd192:{e4,1'b0}+(xl[3]?e4:e3); A_e0<=f0[3]?10'd64:(xz[3]?e4:e5);
    A_dv<=$signed({1'b0,v4})-$signed({1'b0,v5}); A_c<=c4;
    B0<=f0[4]?20'sd0:up3(n5)-A_wd; B1<=f0[4]?20'sd0:A_ne-up3(n5); B2<=f0[4]?20'sd0:A_nw-up3(n5); B3<=(f0[4]||f1[4])?20'sd0:up3(nn5)-up3(n5); B4<=A_ww-A_w;
    Bb<=f0[4]?A_wd:avg[20:1]; B_a<=A_a+A_e0+13'd4;
    B_t<=dv9-A_c; B_c<=A_c; C_n<=$signed(B_t[24:6])+B_c; D_c<=(C_n>32767)?16'sd32767:(C_n<-32768)?-16'sd32768:C_n[15:0];
  end
  rawz_dly #(16,6) dc(clk,ce,D_c,c14);
  rawz_dly #(14,8) dv(clk,ce,v6,v14); rawz_dly #(14,9) dn(clk,ce,n5,n14);

  // ------------------------------------------------------------------ weights, prediction (stages 6..12)
  reg signed [8:0] w0[0:(16<<BW)-1],w1[0:(16<<BW)-1],w2[0:(16<<BW)-1],w3[0:(16<<BW)-1],w4[0:(16<<BW)-1]; reg signed [8:0] W0,W1,W2,W3,W4;
  wire [BW+3:0] pwa={p_addr[BW+7],p_addr[BW+5:6],p_addr[5:3]}, wa={sb[4],zp[5],tp[5]}; wire pw=p_we&&!p_addr[BW+6];
  always @(posedge clk) begin
    if(pw&&p_addr[2:0]==0) w0[pwa]<=p_data; if(pw&&p_addr[2:0]==1) w1[pwa]<=p_data; if(pw&&p_addr[2:0]==2) w2[pwa]<=p_data;
    if(pw&&p_addr[2:0]==3) w3[pwa]<=p_data; if(pw&&p_addr[2:0]==4) w4[pwa]<=p_data;
    if(ce) begin W0<=w0[wa];W1<=w1[wa];W2<=w2[wa];W3<=w3[wa];W4<=w4[wa]; end
  end
  wire signed [28:0] P0,P1,P2,P3,P4;
  rawz_mul #(20,9) mu0(clk,ce,B0,W0,P0),mu1(clk,ce,B1,W1,P1),mu2(clk,ce,B2,W2,P2),mu3(clk,ce,B3,W3,P3),mu4(clk,ce,B4,W4,P4);
  reg signed [29:0] E0,E1,E2,F1,F0; reg signed [30:0] G; wire signed [19:0] b8;
  rawz_dly #(20,2) db(clk,ce,Bb,b8);
  reg [16:0] H; wire signed [23:0] ps=G[30:7]; wire [16:0] pmax=(17'd8<<cfg_d)-17'd8; reg [16:0] pmaxr;
  reg signed [17:0] I_d; reg signed [14:0] I_r; reg [1:0] I_ph; wire [13:0] v12; rawz_dly #(14,6) dv12(clk,ce,v6,v12);
  wire [17:0] iab=I_d[17]?-I_d:I_d;
  always @(posedge clk) begin pmaxr<=pmax; if(ce) begin
    E0<=P0+P1;E1<=P2+P3;E2<=P4+$signed({b8,7'd64}); F0<=E0+E1;F1<=E2; G<=F0+F1;
    H<=ps<0?17'd0:(ps>$signed({7'd0,pmaxr})?pmaxr:ps[16:0]);
    I_d<=$signed({1'b0,v12,3'b0})-$signed({1'b0,H}); I_r<=$signed({1'b0,v12})-$signed({1'b0,H[16:3]}); I_ph<=H[2:1];
    e14<=|iab[17:10]?10'd1023:iab[9:0];
  end end

  // ------------------------------------------------------------------ context, table (stages 15..18)
  reg [9:0] e15,e16,e17; wire [12:0] a15; reg [11:0] K_a; reg [13:0] L_a; reg [4:0] ctx; reg [6:0] tb;
  rawz_dly #(13,9) dac(clk,ce,B_a,a15);
  wire [9:0] ea=xz[13]?10'd64:e15, eb=(xz[13]||xo[13])?10'd64:e16;
  reg [6:0] tab[0:(64<<BW)-1];
  function [4:0] enc(input [12:0] a); casez(a) // 2*log2(a) + next bit - 4, a>=4
    13'b11???????????:enc=21;13'b10???????????:enc=20;13'b011??????????:enc=19;13'b010??????????:enc=18;13'b0011?????????:enc=17;13'b0010?????????:enc=16;
    13'b00011????????:enc=15;13'b00010????????:enc=14;13'b000011???????:enc=13;13'b000010???????:enc=12;13'b0000011??????:enc=11;13'b0000010??????:enc=10;
    13'b00000011?????:enc=9;13'b00000010?????:enc=8;13'b000000011????:enc=7;13'b000000010????:enc=6;13'b0000000011???:enc=5;13'b0000000010???:enc=4;
    13'b00000000011??:enc=3;13'b00000000010??:enc=2;13'b000000000011?:enc=1;default:enc=0; endcase endfunction
  always @(posedge clk) begin
    if(p_we&&p_addr[BW+6]) tab[{p_addr[BW+7],p_addr[BW+5:6],p_addr[4:0]}]<=p_data[6:0];
    if(ce) begin e15<=e14;e16<=e15;e17<=e16; K_a<={ea,1'b0}+ea+eb; L_a<=a15+K_a; ctx<=enc(L_a[12:0]); tb<=tab[{sb[16],zp[17],ctx}]; end
  end

  // ------------------------------------------------------------------ symbol, code table (stages 19..25)
  wire signed [14:0] r18; wire [1:0] ph18; rawz_dly #(17,5) dr(clk,ce,{I_r,I_ph},{r18,ph18});
  reg signed [15:0] O_t,S_s; reg [2:0] k19,k20,k21,k22,k23; reg [5:0] T19,T20; reg [6:0] lo20,lo21,lo22,lo23; reg esc21,esc22,esc23; reg [11:0] ra;
  (* ram_style="block" *) reg [17:0] rom[0:4095]; reg [17:0] r1,r2; initial $readmemh("rawz_vlc.hex",rom);
  wire [2:0] k18=tb[6:4]; wire signed [15:0] sh=O_t>>>k19; wire esc=(S_s<-31)||(S_s>31); wire [5:0] sy=S_s[5:0]+6'd31;
  wire [13:0] v23; rawz_dly #(14,9) dv23(clk,ce,v14,v23);
  wire [3:0] xlen=esc23?cfg_d:{1'b0,k23}; reg [27:0] T_c,U_b; reg [13:0] T_x; reg [4:0] T_l,U_l;
  always @(posedge clk) if(ce) begin
    O_t<=r18+$signed({8'd0,(8'd1<<k18)>>1}); k19<=k18; T19<={tb[3:0],k18==0?ph18:(k18>=3?2'd0:2'd3-k18[1:0])};
    S_s<=sh; k20<=k19; T20<=T19; lo20<=O_t[6:0]&~(7'h7f<<k19);
    ra<={T20,esc?6'd63:sy}; esc21<=esc; k21<=k20; lo21<=lo20;
    r1<=rom[ra]; r2<=r1; esc22<=esc21; esc23<=esc22; k22<=k21; k23<=k22; lo22<=lo21; lo23<=lo22;
    T_c<={14'd0,r2[13:0]}<<xlen; T_x<=esc23?v23:{7'd0,lo23}; T_l<=v[22]?r2[17:14]+xlen:5'd0;
    U_b<=T_c|T_x; U_l<=T_l;
  end

  // ------------------------------------------------------------------ bit packer (stages 26..28), output FIFO
  reg [4:0] pos,V_p; reg [27:0] V_b; reg V_e,V_f,W_e,W_f; reg [59:0] W_w; reg [31:0] ac; reg o_v,o_l; reg [31:0] o_d;
  wire [5:0] ps2={1'b0,fs[24]?5'd0:pos}+U_l;
  always @(posedge clk) begin
    o_v<=0;
    if(ce) begin
      V_b<=v[24]?U_b<<(5'd28-U_l):28'd0; V_p<=fs[24]?5'd0:pos; pos<=ps2[4:0]; V_e<=ps2[5]; V_f<=fs[24];
      W_w<={V_b,32'd0}>>V_p; W_e<=V_e; W_f<=V_f;
      o_v<=W_e|W_f; o_l<=W_f; o_d<=W_f?ac:ac|W_w[59:28];
      ac<=W_f?W_w[59:28]:W_e?{W_w[27:0],4'd0}:ac|W_w[59:28];
    end
    if(rst) begin pos<=0;ac<=0;V_e<=0;V_f<=0;W_e<=0;W_f<=0;V_b<=0;W_w<=0; end
  end
  reg [32:0] ff[0:31]; reg [4:0] wp,rp; reg [32:0] fo; reg fv; wire [4:0] lvl=wp-rp; wire pop=(wp!=rp)&&(!fv||m_ready);
  assign m_valid=fv; assign m_data=fo[31:0]; assign m_last=fo[32];
  always @(posedge clk) begin
    if(o_v) begin ff[wp]<={o_l,o_d}; wp<=wp+1'b1; end
    if(pop) begin fo<=ff[rp]; rp<=rp+1'b1; fv<=1; end else if(m_ready) fv<=0;
    afull<=lvl>=5'd20;
    if(rst) begin wp<=0;rp<=0;fv<=0;afull<=0; end
  end

  // ------------------------------------------------------------------ statistics: every 37th sample, one multiplier
  reg signed [19:0] X0,X1,X2,X3,X4,X5,Xb; reg [13:0] Xv; reg xok,xb; reg [BW-1:0] xzb; reg [2:0] xt; reg [5:0] qc; reg qrun,cgot; reg [4:0] cx; reg [9:0] ce1;
  reg [18:0] ab1; reg [20:0] ab; reg [4:0] lx; reg signed [20:0] sft; reg signed [9:0] q0,q1,q2,q3,q4,q5; reg eb1;
  wire cap=ce&&pkp[5]&&v[5];
  reg signed [19:0] xs; reg signed [20:0] sf1; reg sdn; reg [3:0] sam; reg [5:0] ah; // 7..12: value, 8..13: coarse shift, 9..14: fine, 10..15: store
  wire signed [19:0] xa=qc[1:0]==1?X0:qc[1:0]==2?X1:X2; wire [19:0] xabs=xa[19]?-xa:xa;
  
  wire signed [9:0] sat=sft>511?10'sd511:sft<-512?-10'sd512:sft[9:0];
  wire [5:0] pj=qc-6'd10; reg [2:0] ii,kk,ri,rk; reg [4:0] rj; reg risp,risc; reg [5:0] rcs; // product pj -> operands
  always @* case(pj[4:0]) 0:{ii,kk}={3'd0,3'd0};1:{ii,kk}={3'd1,3'd0};2:{ii,kk}={3'd1,3'd1};3:{ii,kk}={3'd2,3'd0};4:{ii,kk}={3'd2,3'd1};5:{ii,kk}={3'd2,3'd2};
    6:{ii,kk}={3'd3,3'd0};7:{ii,kk}={3'd3,3'd1};8:{ii,kk}={3'd3,3'd2};9:{ii,kk}={3'd3,3'd3};10:{ii,kk}={3'd4,3'd0};11:{ii,kk}={3'd4,3'd1};12:{ii,kk}={3'd4,3'd2};13:{ii,kk}={3'd4,3'd3};14:{ii,kk}={3'd4,3'd4};
    15:{ii,kk}={3'd0,3'd5};16:{ii,kk}={3'd1,3'd5};17:{ii,kk}={3'd2,3'd5};18:{ii,kk}={3'd3,3'd5};default:{ii,kk}={3'd4,3'd5}; endcase
  function signed [9:0] pick(input [2:0] s,input signed [9:0] a0,a1,a2,a3,a4,a5); pick=s==0?a0:s==1?a1:s==2?a2:s==3?a3:s==4?a4:a5; endfunction
  reg signed [10:0] pa,pb; reg pv1,pv2,pv3,pv4; reg [BW+7:0] pa1,pa2,pa3,pa4; reg bk1,bk2,bk3,bk4; wire signed [21:0] pm2; rawz_mul #(11,11) mst(clk,1'b1,pa,pb,pm2); reg [31:0] sum;
  wire isp=qrun&&qc>=10&&qc<30, isc=qrun&&(qc==30||qc==31)&&cgot;
  always @(posedge clk) begin
    if(cap) begin X0<=B0;X1<=B1;X2<=B2;X3<=B3;X4<=B4;Xb<=Bb;Xv<=v6;xok<=ok[5];xb<=sb[5];xzb<=zp[6];xt<=tp[6];qc<=0;qrun<=1;cgot<=0;
      if(sb[5]!=eb1) begin eb1<=sb[5]; q_strips<=q_strips+1'b1; end
    end else if(qrun&&(qc<30||cgot)) begin qc<=qc+1'b1; if(qc==31) qrun<=0; end
    if(ce&&pkp[16]&&v[16]) begin cx<=ctx; ce1<=e17; cgot<=1; end
    if(qc==0) begin X5<=up3(Xv)-Xb; ab<=16; end
    ab1<=xabs[18:0]; if(qc>=2&&qc<=4) ab<=ab+ab1;
    ah<={|ab[20:17],|ab[16:13],|ab[12:9],|ab[8:5],2'b00};
    if(qc==6) lx<=ah[5]?(ab[20]?5'd20:ab[19]?5'd19:ab[18]?5'd18:5'd17):ah[4]?(ab[16]?5'd16:ab[15]?5'd15:ab[14]?5'd14:5'd13):ah[3]?(ab[12]?5'd12:ab[11]?5'd11:ab[10]?5'd10:5'd9):ah[2]?(ab[8]?5'd8:ab[7]?5'd7:ab[6]?5'd6:5'd5):5'd4;
    case(qc) 7:xs<=X0;8:xs<=X1;9:xs<=X2;10:xs<=X3;11:xs<=X4;default:xs<=X5; endcase
    if(qc==7) begin sdn<=lx>6; sam<=lx>6?lx-5'd6:5'd6-lx; end
    sf1<=sdn?xs>>>{sam[3:2],2'b00}:xs; sft<=sdn?sf1>>>sam[1:0]:sf1<<<sam[1:0];
    case(qc) 10:q0<=sat;11:q1<=sat;12:q2<=sat;13:q3<=sat;14:q4<=sat;15:q5<=sat;default:; endcase
    ri<=ii;rk<=kk;rj<=pj[4:0];risp<=isp;risc<=isc;rcs<={cx,qc[0]};
    pv1<=(risp&&xok)||risc; bk1<=xb; pa1<=risp?{xzb,xt,rj}:{xzb,rcs[5:3],5'd20+{2'b0,rcs[2:0]}};
    pa<=risp?pick(ri,q0,q1,q2,q3,q4,q5):(rcs[0]?11'sd1:$signed({1'b0,ce1})); pb<=risp?pick(rk,q0,q1,q2,q3,q4,q5):11'sd1;
    pv2<=pv1;pv3<=pv2;pv4<=pv3; pa2<=pa1;pa3<=pa2;pa4<=pa3; bk2<=bk1;bk3<=bk2;bk4<=bk3;
    sum<=(bk3?s1:s0)+{{10{pm2[21]}},pm2};
    if(start) begin q_strips<=0; eb1<=0; end
    if(rst) begin qrun<=0;risp<=0;risc<=0;pv1<=0;pv2<=0;pv3<=0;pv4<=0;eb1<=0; end
  end
  // one memory per bank; the bank being filled belongs to the core, the other one to software
  (* ram_style="block" *) reg [31:0] sa[0:(256<<BW)-1]; (* ram_style="block" *) reg [31:0] sbm[0:(256<<BW)-1]; reg [31:0] s0,s1; reg qr1,qb1; reg [BW+7:0] qa1; reg qr2; reg [31:0] qd;
  // software reads (and so clears) both banks once before the first start
  wire u0=pv2&&!bk2, u1=pv2&&bk2;            // core reads bank 0 / 1 in stage 3
  wire wu0=pv4&&!bk4, wu1=pv4&&bk4;
  always @(posedge clk) begin
    s0<=sa[u0?pa2:q_addr[BW+7:0]]; s1<=sbm[u1?pa2:q_addr[BW+7:0]];
    if(wu0||(qr1&&!qb1)) sa[wu0?pa4:qa1]<=wu0?sum:32'd0;
    if(wu1||(qr1&&qb1)) sbm[wu1?pa4:qa1]<=wu1?sum:32'd0;
    qr1<=q_rd; qb1<=q_addr[BW+8]; qa1<=q_addr[BW+7:0]; qd<=qb1?s1:s0;
  end
  assign q_data=qd;
endmodule
`default_nettype wire
