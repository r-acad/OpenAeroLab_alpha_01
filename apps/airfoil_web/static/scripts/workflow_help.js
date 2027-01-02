/* Airfoil Lab help: how to use the page, and what each field means. No solver settings live here. */
(() => {
  "use strict";
  const $=id=>document.getElementById(id);
  const descriptions={
    "backend":["Solver","Choose the solver first: every section then shows only the inputs that solver uses. Low-speed 2D CFD is the default for clean airfoils and Gurney flaps. Compressible CFD covers Mach 0.02 to 0.98; Species / cavitation CFD covers water and vapor; LBM 3D extrudes the section along a periodic span; JXfoil and XFOIL are panel methods. Comparison runs start two or three solvers on the same case."],
    "source-kind":["Airfoil source","Open an XFOIL coordinate file for your own section, or choose a built-in airfoil."],
    "dat-file":["Airfoil coordinate file","Choose an XFOIL .dat text file. An optional title can precede x y coordinate pairs. Both a continuous contour and the two-surface count format are accepted. The chord is normalized to one; a saved study embeds the coordinates."],
    "reynolds":["Reynolds number","Re = freestream speed × chord / kinematic viscosity. Enter the value for your experiment or operating point. Low-speed CFD uses this to set viscosity; the default is 3 million."],
    "alpha":["Angle of attack","The angle in degrees between the incoming flow and the airfoil chord. Positive angles raise the leading edge relative to the flow. Near stall, inspect the flow and convergence before interpreting forces."],
    "mach":["Mach number","Freestream speed divided by the speed of sound. Low-speed CFD is incompressible and ignores Mach; this input appears only for solvers that use it."],
    "ncrit":["Transition Ncrit","How far the disturbances in the laminar layer grow before it turns turbulent: 9 for a very quiet stream, 5 to 6 for the wind tunnels compared in the README, less in a noisier stream. XFOIL and JXfoil use it, and the low-speed CFD unless its boundary layer is turbulent from the nose."],
    "control-enabled":["Control surface","Turn the rear part of the section about a hinge, as an aileron, elevator, rudder or plain flap does; the gap is sealed. The low-speed CFD, JXfoil and XFOIL all use the same turned outline, and the low-speed mesh is finer at the hinge. For control power, sweep the angle of attack with the control turned and undeflected and compare the largest lift. Beyond about 15 degrees the flow often leaves the control: there the computed largest lift has been above the wind tunnel's."],
"control-hinge":["Hinge station","Distance of the hinge from the leading edge, in chords. A hinge at 0.75 gives a control of a quarter of the chord."],
"control-angle":["Control angle","Deflection in degrees. Positive turns the trailing edge down and adds lift. The low-speed mesh takes angles up to about 40 degrees."],
"control-height":["Hinge height","Where the hinge lies between the lower surface (0) and the upper surface (1). On the side that opens the control's nose is round about the hinge and touches the surface, so its radius is the hinge's distance from that surface; the page shows it, and the outline follows the nose without a corner. On the other side the control moves into the fixed part and the two surfaces meet in a corner. Midway the nose is one circle for both directions. The nose in view is always round: Lower side and Upper side put the hinge a tenth of the way in from that surface, because a hinge on the surface itself would leave a corner where it opens. A control turned towards its nearer surface may need the nose cut back on the other side."],
"gurney-enabled":["Gurney flap","Add a straight, thin plate perpendicular to the chord at the trailing edge. The lower-side default extends below the airfoil. Low-speed flaps require finite trailing-edge coordinates: a closed trailing edge is refused, preserving your source section. The clean and flap cases use matching solver settings. Compare at the same Reynolds number and angle."],
    "gurney-height":["Gurney flap height","Height divided by chord: 0.01 is a 1% chord flap. For a symmetric plate, the entered height is the total, split equally above and below the trailing edge."],
    "gurney-mode":["Gurney flap side","Lower places the flap below the trailing edge, upper above it, and symmetric places half the entered height on each side. The plate is normal to the chord."],
    "preview-resolution":["Mesh resolution","The one resolution of the compressible and Species meshes: Create mesh and Run both use it. Standard uses curvature-aware leading-edge spacing. The actual block dimensions and total cells appear after Create mesh."],
    "trailing-edge-thickness":["CFD trailing-edge thickness","Optional override of the trailing-edge thickness used by the CFD mesh, as a fraction of chord. Leave blank to keep the section as given. XFOIL and JXfoil keep the source section."],
    "rans-method":["Steady solution method","How steady compressible CFD approaches a solution. Standard explicit is the ordinary choice. Implicit Newton (CPU) is a development result, not validated: a Newton–Krylov march with SST on the CPU in double precision, always on the marched regular mesh, starting cold on three mesh levels at every angle. It is meant for steady compressible cases with a sharp or a blunt trailing edge and takes minutes per case. Step limit bounds its fine level (at most 600, the default). Its point is marked completed only when lift and drag settle on the fine mesh and the flow residuals fall below 1e-6 of their starting value; otherwise it is marked not converged and the fields remain a diagnostic state. The GPU switch, Stop when converged, the scaled mass ceiling, the SFD filter precision, the RK weights and streamline alignment do not apply to it."],
    "lowspeed-resolution":["Low-speed mesh","Standard is the recommended mesh. Fine subdivides the C+H mesh of a blunt trailing edge once more (four times the cells); on a sharp trailing edge it has 127,232 cells instead of 73,728, thinner at the wall and finer along the section, and its drag is still about 1 % too high at most in turbulent flow and 3 % or a little more on laminar sections, away from the stall. The mesh is built when you Run, or use Create mesh to inspect its quality first."],
    "lowspeed-march":["Low-speed solution method","Steady mode is the default: it solves for the steady flow directly, first on a mesh with every second line and then on this one, and stops at the same limits as the time march. Time march is the earlier method, many times slower; it gives the same forces and is kept for comparison."],
    "lowspeed-tu":["Freestream turbulence intensity","The turbulent velocity fluctuation level as a percentage of freestream speed. The default is 1%. Change it when a measured inlet condition is available."],
    "lowspeed-mut-ratio":["Freestream eddy viscosity ratio","The ratio of modeled turbulent viscosity to molecular viscosity in the freestream. The default is 10. Match it between clean and flap comparisons."],
    "lowspeed-transition":["Boundary layer","Laminar up to predicted transition is the default: on each side the layer is laminar up to the point where the CFD's own surface pressure predicts transition at the given Ncrit. If the laminar layer separates first, transition follows a short way behind. If the solution stops converging, or its coarse start ends with a transition point that does not agree with the flow, the CFD's wall friction is read as well, and the result says so. It is for a smooth section. Below a Reynolds number of 500,000 it may not settle. Choose Turbulent from the nose for a rough, dirty or tripped section: the turbulence model then acts on the whole section. The time march is always turbulent from the nose."],
    "lowspeed-steady-tol":["Momentum steady limit","The absolute steady momentum residual limit. The default is 1e-6. Larger limits may stop earlier; compare forces and fields against a tighter result before adopting them."],
    "lowspeed-turb-steady-tol":["Turbulence steady limit","The steady residual limit for both turbulence equations. The default is 1e-7. A nearly constant lift or drag history alone does not show that these equations have settled."],
    "lowspeed-gpu":["GPU execution","Selected when the machine has an NVIDIA GPU, which is several times faster than the CPU here. The job waits if another solver owns the GPU. Both paths retain the same convergence checks."],
    "sweep-enabled":["Multiple angles","Run a sequence of angles using the same geometry and flow settings. Completed points are retained if a later angle is stopped. Near stall, sweep direction and starting state can affect a steady branch."],
    "create-mesh":["Create mesh","Preview the same mesh that Run will use without starting the flow calculation. Inspect the trailing edge, flap tip, and mesh-quality report. Running a case also creates the mesh automatically."],
    "cancel-button":["Cancel run","Requests a stop for the current job. Completed points, recorded fields, and logs remain available. The current operation may need to finish before the job reaches Cancelled."],
    "field-kind":["Flow field quantity","Choose a saved flow quantity. Low-speed velocity is shown relative to freestream speed; the app uses the units recorded with the field. A saved field can be inspected even if the run did not converge."],
    "show-reference":["Validation reference","Show measured data when matching reference conditions are available. A reference overlay does not establish that a computed case has converged or is independent of mesh resolution."]
  };
  // How to use the page, in the order a user works.
  const workflow=[
    "Solver: choose it first. Every section below then shows only what that solver uses. Low-speed 2D CFD is the default.",
    "Airfoil: type a NACA number, search the UIUC database, open a coordinate file, or draw a section in the NURBS designer. A control surface (low-speed CFD, JXfoil, XFOIL) or a Gurney flap (low-speed CFD, LBM 3D) is added here.",
    "Flow: enter Reynolds number and angle, and Mach where the solver uses it. Switch on the angle sweep for a polar.",
    "Mesh and Solver settings: the defaults suit an ordinary run. Run creates the mesh by itself; Create mesh shows it first.",
    "Run analysis: the page follows the run and opens the flow field, the results or the polar when it ends. Cancel keeps what is complete.",
    "Read the forces in the bar above the views, and look at Convergence before using a force or a field."
  ];
  const viewing=[
    "Pictures and charts: turn the wheel to zoom, drag a box to zoom into it, drag with the right button (or Shift) to pan, double-click to fit.",
    "LE and TE jump to the leading and trailing edge. Point at a picture or a curve to read its value.",
    "In 3D, drag to orbit, drag with the right button to pan, and turn the wheel to zoom."
  ];
  const notes=[
    "Each section heading shows the values it holds, so a closed section can still be read. Advanced groups hold rarely needed settings.",
    "Open… brings back a saved run or study, or loads a published case with its measured data. Save keeps the set-up, the section and a link to its results.",
    "Keyboard: Ctrl+K finds any setting, Ctrl+S saves, Ctrl+O opens, F fits the view.",
    "Implicit Newton (CPU): select Compressible CFD, then the steady solution method Implicit Newton (CPU) in Solver settings. It is for steady compressible cases on the CPU, with a sharp or a blunt trailing edge, in minutes per case, and always runs on the Marched regular mesh (one block for a closed edge, a C block plus a strip for a blunt one). Development result, not validated."
  ];
  const designer=[
    "Drag a control point (circle) to move it; with Shift it moves along the curve normal. Arrow keys nudge the selected point (Shift ×10).",
    "Drag a trailing-edge end (square) to move the edge up or down.",
    "Drag a knot (diamond, or its line in the curvature chart) to slide it. Double-click the curve to add a knot; right-click or Delete removes it.",
    "Turn the wheel to zoom at the cursor, drag empty space to pan, double-click empty space or press F to fit. Ctrl+Z and Ctrl+Y undo and redo."
  ];
  let dialog;
  function openDialog(title,build){
    if(!dialog){
      dialog=document.createElement("dialog");dialog.className="field-help-dialog";dialog.id="field-help-dialog";
      dialog.setAttribute("aria-labelledby","field-help-title");
      dialog.innerHTML='<div class="dialog-head"><h2 id="field-help-title"></h2><button type="button" class="icon-button" aria-label="Close" title="Close (Esc)">&times;</button></div><div id="field-help-body" class="dialog-body"></div>';
      dialog.querySelector("button").addEventListener("click",()=>dialog.close());document.body.append(dialog);
    }
    $("field-help-title").textContent=title;
    const body=$("field-help-body");body.replaceChildren();build(body);
    dialog.showModal();dialog.querySelector("button").focus();
  }
  const paragraph=text=>{const node=document.createElement("p");node.textContent=text;return node;};
  const heading=text=>{const node=document.createElement("h3");node.textContent=text;return node;};
  const listOf=(type,items)=>{const list=document.createElement(type);for(const text of items){const item=document.createElement("li");item.textContent=text;list.append(item);}return list;};
  function showHelp(title,text){openDialog(title,body=>body.append(paragraph(text)));}
  function showWorkflow(){
    openDialog("How to use Airfoil Lab",body=>body.append(listOf("ol",workflow),heading("Views"),listOf("ul",viewing),heading("Good to know"),listOf("ul",notes)));
  }
  function attach(id,title,text){
    const control=$(id);if(!control)return;
    control.title=text;
    const label=control.closest("label"),name=label?.querySelector(":scope > span");
    if(!name||name.querySelector(".info-button")||label.matches(".toggle-chip"))return;
    const button=document.createElement("button");button.type="button";button.className="info-button";button.textContent="?";
    button.title=text;button.setAttribute("aria-label",`Information: ${title}`);button.setAttribute("aria-haspopup","dialog");
    button.addEventListener("click",event=>{event.preventDefault();event.stopPropagation();showHelp(title,text);});
    name.append(button);
  }
  for(const [id,[title,text]] of Object.entries(descriptions))attach(id,title,text);
  window.AirfoilContextHelp={refresh(){
    for(const [id,[,text]] of Object.entries(descriptions)){const control=$(id);if(control&&!control.disabled)control.title=text;}
  }};
  document.querySelectorAll('[data-help="designer"]').forEach(button=>button.addEventListener("click",()=>openDialog("How to edit the section",body=>body.append(listOf("ul",designer)))));
  window.addEventListener("workbench-help",showWorkflow);
})();
