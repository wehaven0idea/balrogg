// timing harness: all ports registered, driven from one pin and folded to one pin
module wrap #(parameter AW=14,BW=2)(input wire clkp,input wire si,input wire [2:0] c,output reg so);
 wire clk; BUFG b(.I(clkp),.O(clk)); localparam NI=1+13+(BW+1)+16+4+8+1+14+1+1+(BW+8)+9+1+1+(BW+9), NO=1+1+32+1+32+11+1;
 reg [NI-1:0] sh,in; reg [NO-1:0] o1,o2; wire [NO-1:0] o; reg rst;
 always @(posedge clk) begin rst<=c[0]; sh<={sh[NI-2:0],si}; if(c[1]) in<=sh; o1<=o; o2<=c[2]?o1:{o2[NO-2:0],1'b0}; so<=o2[NO-1]; end
 wire start,s_valid,m_ready,p_we,p_commit,q_rd; wire [12:0] w; wire [BW:0] z; wire [15:0] h; wire [3:0] d; wire [7:0] cr; wire [13:0] sd; wire [BW+7:0] pa; wire [8:0] pd; wire [BW+8:0] qa;
 assign {start,w,z,h,d,cr,s_valid,sd,m_ready,p_we,pa,pd,p_commit,q_rd,qa}=in;
 rawz #(.AW(AW),.BW(BW)) u(.clk(clk),.rst(rst),.start(start),.cfg_w(w),.cfg_z(z),.cfg_h(h),.cfg_d(d),.cfg_cr(cr),.s_valid(s_valid),.s_ready(o[0]),.s_data(sd),.m_valid(o[1]),.m_ready(m_ready),.m_data(o[33:2]),.m_last(o[34]),
  .p_we(p_we),.p_addr(pa),.p_data(pd),.p_commit(p_commit),.q_rd(q_rd),.q_addr(qa),.q_data(o[66:35]),.q_strips(o[77:67]),.busy(o[78]));
endmodule
