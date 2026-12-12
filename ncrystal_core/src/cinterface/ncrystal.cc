////////////////////////////////////////////////////////////////////////////////
//                                                                            //
//  This file is part of NCrystal (see https://mctools.github.io/ncrystal/)   //
//                                                                            //
//  Copyright 2015-2026 NCrystal developers                                   //
//                                                                            //
//  Licensed under the Apache License, Version 2.0 (the "License");           //
//  you may not use this file except in compliance with the License.          //
//  You may obtain a copy of the License at                                   //
//                                                                            //
//      http://www.apache.org/licenses/LICENSE-2.0                            //
//                                                                            //
//  Unless required by applicable law or agreed to in writing, software       //
//  distributed under the License is distributed on an "AS IS" BASIS,         //
//  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  //
//  See the License for the specific language governing permissions and       //
//  limitations under the License.                                            //
//                                                                            //
////////////////////////////////////////////////////////////////////////////////

#include "NCrystal/cinterface/ncrystal.h"
#include "NCrystal/interfaces/NCRNG.hh"
#include "NCrystal/misc/NCMsgCtrl.hh"
#include "NCrystal/internal/utils/NCMsg.hh"
#include "NCrystal/internal/infobld/NCInfoBuilder.hh"
#include "NCrystal/factories/NCMatCfg.hh"
#include "NCrystal/factories/NCFactImpl.hh"
#include "NCrystal/factories/NCFact.hh"
#include "NCrystal/plugins/NCPluginMgmt.hh"
#include "NCrystal/factories/NCDataSources.hh"
#include "NCrystal/internal/dyninfoutils/NCDynInfoUtils.hh"
#include "NCrystal/internal/extd_utils/NCPlaneProvider.hh"
#include "NCrystal/dump/NCDump.hh"
#include "NCrystal/internal/utils/NCMath.hh"
#include "NCrystal/internal/utils/NCString.hh"
#include "NCrystal/internal/utils/NCAtomUtils.hh"
#include "NCrystal/internal/phys_utils/NCDebyeMSD.hh"
#include "NCrystal/internal/utils/NCLatticeUtils.hh"//TODO: might not be needed eventually
#include "NCrystal/internal/phys_utils/NCEqRefl.hh"//TODO: might not be needed eventually
#include "NCrystal/internal/atomdb/NCAtomDB.hh"
#include "NCrystal/internal/vdos/NCVDOSEval.hh"
#include "NCrystal/internal/vdos/NCVDOSGn.hh"
#include "NCrystal/internal/vdos/NCVDOSToScatKnl.hh"
#include "NCrystal/internal/sab/NCSABUtils.hh"
#include "NCrystal/threads/NCFactThreads.hh"
#include "NCrystal/internal/ncmat/NCParseNCMAT.hh"
#include "NCrystal/misc/NCCompositionUtils.hh"
#include "NCrystal/internal/query/NCQuery.hh"
#include "NCrystal/internal/sgsym/NCSpaceGroup.hh"
#include "NCrystal/internal/sgsym/NCStructRefiner.hh"
#include <cstdio>
#include <chrono>
#include <map>
#include <sstream>
#ifndef NCRYSTAL_DISABLE_THREADS
#  include <thread>
#endif

namespace NCRYSTAL_NAMESPACE {

  namespace NCCInterface {

    namespace {

    //Combine two 32bit halves (passed as unsigned long, since C90 has no
    //64bit integer type) into a 64bit value. Comparisons are done in uint64_t,
    //to avoid "always false" warnings where unsigned long is 32bit:
    std::uint64_t combineHiLo32( unsigned long hi, unsigned long lo )
    {
      const std::uint64_t h = hi;
      const std::uint64_t l = lo;
      constexpr std::uint64_t max32 = 0xFFFFFFFFULL;
      if ( h > max32 || l > max32 )
        NCRYSTAL_THROW(BadInput,"64bit value provided via two halves where"
                       " at least one half is not less than 2^32.");
      return ( h << 32 ) | l;
    }

    using ObjectTypeID = uint32_t;

    class AtomDataObj : private MoveOnly {
      //Hold AtomData and related info. This wrapper class is associated with a
      //particular Info instance, and therefore also knows the displayLabel
      //(unless a sub-component, or atomdata is from the composition vector). It
      //also caches some strings which would otherwise be temporary objects,
      //making it safe to return their values to C code. Note that the
      //displayLabels are only valid in connection with a particular Info
      //object, and only "top-level" atoms, the ones with an AtomIndex on the
      //Info object, have a displayLabel.
      shared_obj<const AtomData> m_atomDataSO;
      std::unique_ptr<std::string> m_displayLabel_ptr;
      std::unique_ptr<std::string> m_description_ptr;

    public:
      AtomDataObj( AtomDataSP ad, std::string displayLabel = "" )
        : m_atomDataSO(std::move(ad)),
          m_displayLabel_ptr( displayLabel.empty() ? nullptr : ncmake_unique<std::string>(std::move(displayLabel)) ),
          m_description_ptr([this]() -> decltype(m_description_ptr)
          {
            std::string descr = m_atomDataSO->description(false);
            if ( m_displayLabel_ptr != nullptr && descr == *m_displayLabel_ptr )
              return nullptr;
            return ncmake_unique<std::string>(std::move(descr));
          }())
      {
      }

      constexpr const AtomData& atomData() const noexcept { return m_atomDataSO; }

      const std::string& displayLabel() const noexcept
      {
        static const std::string s_empty;
        return !m_displayLabel_ptr ? s_empty : *m_displayLabel_ptr;
      }
      const std::string& description() const ncnoexceptndebug
      {
        nc_assert( m_description_ptr != nullptr || m_displayLabel_ptr != nullptr );
        return m_description_ptr!=nullptr ? *m_description_ptr : *m_displayLabel_ptr;
      }

    };

    ObjectTypeID extractObjectTypeID(void*addr)
    {
      return *reinterpret_cast<ObjectTypeID*>(addr);
    }

    template<class TWrappedClass>
    TWrappedClass* tryCastWrapper(void* addr)
    {
      if (!addr)
        NCRYSTAL_THROW2(LogicError, "Could not extract " << TWrappedClass::wrapped_def::name()
                        << " object from provided handle in the C-interfaces. The provided"
                        << " handle was invalid (the internal state was a null pointer).");
      if ( extractObjectTypeID(addr) == TWrappedClass::wrapped_def::object_typeid )
        return reinterpret_cast<typename TWrappedClass::FingerPrint*>(addr)->wrapped;
      return nullptr;
    }

    template<class TWrappedClass>
    TWrappedClass& forceCastWrapper(void* addr)
    {
      TWrappedClass* t = tryCastWrapper<TWrappedClass>(addr);
      if (!t)
        NCRYSTAL_THROW2(LogicError, "Could not extract " << TWrappedClass::wrapped_def::name()
                        << " object from provided handle in the C-interfaces. Likely this is a"
                        << " sign of passing the wrong type of object handle to a function.");
      return *t;
    }

    template<class TWrappedClass>
    TWrappedClass& extractWrapperImpl(typename TWrappedClass::wrapped_def::c_handle_type h) {
      return forceCastWrapper<TWrappedClass>(h.internal);
    }

    template <class WrappedDef>
    struct Wrapped : private NoCopyMove {
    public:
      using object_type = typename WrappedDef::object_type;
      using c_handle_type = typename WrappedDef::c_handle_type;
      using wrapped_def = WrappedDef;
      static constexpr ObjectTypeID object_typeid() { return WrappedDef::object_typeid; };

      template<typename ...Args>
      Wrapped( Args&& ...args ) : m_obj(std::forward<Args>(args)...)
      {
        m_fingerprint.wrapped = this;
      }

      object_type& obj() { return m_obj; }
      const object_type& obj() const { return m_obj; }

      void ref() noexcept { ++m_refcount; }
      uint_fast32_t refCount() const noexcept { return m_refcount.load(); }
      bool unref() noexcept
      {
        //returns true if unref leads to deletion
        if ( m_refcount.fetch_sub(1) == 1 ) {
          delete this;
          return true;
        }
        return false;
      }

      struct FingerPrint {
        ObjectTypeID m_typecheck_value = WrappedDef::object_typeid;//simple trick to try to detect wrong usage of the C interfaces.
        Wrapped * wrapped;
        //This Fingerprint struct is "standard layout", even though the Wrapped
        //class itself might not be. This is important because we can then
        //access the m_typecheck_value field below through a pointer to the
        //struct itself, via a cast:
        //
        //  section 9.2 [class.mem]):
        //  A pointer to a standard-layout struct object, suitably converted using
        //  a reinterpret_cast, points to its initial member (or if that member is
        //  a bit-field, then to the unit in which it resides) and vice versa.
        //
        //So in order to follow the standard (and thus be more portable) we add
        //an additional layer of indirection through the fingerprint
        //struct. However, as m_fingerprint resides on Wrapped, the indirection
        //is with highest level of cache-locality.
      };
      static_assert(std::is_standard_layout<FingerPrint>::value,"");
      void * addressForCHandle() { return &m_fingerprint; }
    private:
      FingerPrint m_fingerprint;
      std::atomic<uint_fast32_t> m_refcount = {1};
      object_type m_obj;
      ~Wrapped() = default;
    };

    template<class TWrappedClass,typename ...Args>
    typename TWrappedClass::wrapped_def::c_handle_type createNewCHandle( Args&& ...args )
    {
      typename TWrappedClass::wrapped_def::c_handle_type handle;
      auto w = new TWrappedClass( std::forward<Args>(args)... );
      handle.internal = w->addressForCHandle();
      return handle;
    }

    ////////////////////////////////////////////////////////////////////////////////////
    //Info objects:
    struct WrappedDef_Info {
      using object_type = shared_obj<const Info>;
      using c_handle_type = ncrystal_info_t;
      static constexpr ObjectTypeID object_typeid = 0xcac4c93f;//randomly generated 32 bits
      static constexpr const char * name() { return "Info"; }
    };
    using Wrapped_Info = Wrapped<WrappedDef_Info>;
    //not used: Wrapped_Info& extractWrapper(Wrapped_Info::c_handle_type h) { return extractWrapperImpl<Wrapped_Info>(h); }
    Wrapped_Info::object_type& extract(Wrapped_Info::c_handle_type h) { return extractWrapperImpl<Wrapped_Info>(h).obj(); }

    ////////////////////////////////////////////////////////////////////////////////////
    //Scatter objects:
    struct WrappedDef_Scatter {
      using object_type = Scatter;
      using c_handle_type = ncrystal_scatter_t;
      static constexpr ObjectTypeID object_typeid = 0x7d6b0637;//randomly generated 32 bits
      static constexpr const char * name() { return "Scatter"; }
    };
    using Wrapped_Scatter = Wrapped<WrappedDef_Scatter>;
    //not used: Wrapped_Scatter& extractWrapper(Wrapped_Scatter::c_handle_type h) { return extractWrapperImpl<Wrapped_Scatter>(h); }
    Wrapped_Scatter::object_type& extract(Wrapped_Scatter::c_handle_type h) { return extractWrapperImpl<Wrapped_Scatter>(h).obj(); }

    ////////////////////////////////////////////////////////////////////////////////////
    //Absorption objects:
    struct WrappedDef_Absorption {
      using object_type = Absorption;
      using c_handle_type = ncrystal_absorption_t;
      static constexpr ObjectTypeID object_typeid = 0xede2eb9d;//randomly generated 32 bits
      static constexpr const char * name() { return "Absorption"; }
    };
    using Wrapped_Absorption = Wrapped<WrappedDef_Absorption>;
    //not used: Wrapped_Absorption& extractWrapper(Wrapped_Absorption::c_handle_type h) { return extractWrapperImpl<Wrapped_Absorption>(h); }
    Wrapped_Absorption::object_type& extract(Wrapped_Absorption::c_handle_type h) { return extractWrapperImpl<Wrapped_Absorption>(h).obj(); }

    ////////////////////////////////////////////////////////////////////////////////////
    //AtomData objects:
    struct WrappedDef_AtomData {
      using object_type = AtomDataObj;
      using c_handle_type = ncrystal_atomdata_t;
      static constexpr ObjectTypeID object_typeid = 0x66ece79c;//randomly generated 32 bits
      static constexpr const char * name() { return "AtomData"; }
    };
    using Wrapped_AtomData = Wrapped<WrappedDef_AtomData>;
    //not used: Wrapped_AtomData& extractWrapper(Wrapped_AtomData::c_handle_type h) { return extractWrapperImpl<Wrapped_AtomData>(h); }
    Wrapped_AtomData::object_type& extract(Wrapped_AtomData::c_handle_type h) { return extractWrapperImpl<Wrapped_AtomData>(h).obj(); }

    Process& extractProcess(ncrystal_process_t h)
    {
      ObjectTypeID objtypeid = h.internal ? extractObjectTypeID(h.internal) : 0x0;
      if ( objtypeid == Wrapped_Scatter::object_typeid() )
        return reinterpret_cast<Wrapped_Scatter::FingerPrint*>(h.internal)->wrapped->obj();
      if ( objtypeid != Wrapped_Absorption::object_typeid() )
        NCRYSTAL_THROW(LogicError,"Invalid ncrystal_process_t handle.");
      return reinterpret_cast<Wrapped_Absorption::FingerPrint*>(h.internal)->wrapped->obj();
    }

    void * & internal(void*o) {
      //Object is here a pointer to a struct like ncrystal_xxx_t. As these structs are
      //all standard-layout, it is guaranteed by the standard that we can
      //reinterpret cast to a pointer to the first data member (which is a
      //"void*").:
      static_assert(std::is_standard_layout<ncrystal_scatter_t>::value,"");
      static_assert(std::is_standard_layout<ncrystal_process_t>::value,"");
      static_assert(std::is_standard_layout<ncrystal_absorption_t>::value,"");
      static_assert(std::is_standard_layout<ncrystal_atomdata_t>::value,"");
      static_assert(std::is_standard_layout<ncrystal_info_t>::value,"");
      return *reinterpret_cast<void**>(o);
    }

    void throwInvalidHandleType(const char * fctname)
    {
      NCRYSTAL_THROW2(LogicError, "Invalid object handle type passed to " << fctname
                      << ". Note that you must provide the address of the handle and"
                      " not the handle itself.");
    }

    //Atomic, since they might be read and modified from different threads:
    using custom_error_handler_t = void (*)(char *,char*);
    static std::atomic<int> quietonerror(0);
    static std::atomic<int> haltonerror(1);
    static std::atomic<custom_error_handler_t> custom_error_handler(nullptr);

    //Error state is kept per thread (keyed on thread id, guarded by a mutex,
    //since we so far are trying to avoid usage of thread_local in the NCrystal
    //library), so an error in one thread is never reported in another. Entries
    //only change via their own thread, so returned char pointers generally stay
    //valid until that thread clears them. With the exception is that the oldest
    //entries are discarded if there are too many, since threads might end
    //without clearing their error state.
#ifndef NCRYSTAL_DISABLE_THREADS
    using ThreadID = std::thread::id;
    ThreadID currentThreadID() { return std::this_thread::get_id(); }
#else
    using ThreadID = int;
    ThreadID currentThreadID() { return 1; }//always the same
#endif
    struct ErrorState {
      char errmsg[4096];
      char errtype[64];
      std::uint64_t seqno = 0;//higher means more recent
    };
    struct ErrorStates {
      std::mutex mtx;
      std::map<ThreadID,ErrorState> states;
      std::uint64_t nextseqno = 1;
      static constexpr std::size_t max_nstates = 1024;
      //states.size(), but readable without the lock (only written with it):
      std::atomic<std::size_t> nstates{0};
    };
    ErrorStates& errorStates()
    {
      static ErrorStates s_states;
      return s_states;
    }
    const ErrorState* currentErrorState()
    {
      auto& es = errorStates();
      //Lock-free fast path for the normal case where no thread has an error
      //state. Safe since a thread only looks up its own entry, which it
      //inserted itself (so it can not see nstates==0 while that exists):
      if ( es.nstates.load( std::memory_order_relaxed ) == 0 )
        return nullptr;
      NCRYSTAL_LOCK_GUARD(es.mtx);
      auto it = es.states.find( currentThreadID() );
      return it == es.states.end() ? nullptr : &it->second;
    }

    void setError(const char *msg, const char * etype = 0) noexcept {
      if (!etype)
        etype="ncrystal_c-interface";
      ErrorState* state;
      {
        auto& es = errorStates();
        NCRYSTAL_LOCK_GUARD(es.mtx);
        state = &es.states[ currentThreadID() ];
        state->seqno = es.nextseqno++;
        if ( es.states.size() > ErrorStates::max_nstates ) {
          //Discard the oldest entry (which can not be the current one):
          auto itOldest = es.states.begin();
          for ( auto it = es.states.begin(); it != es.states.end(); ++it )
            if ( it->second.seqno < itOldest->second.seqno )
              itOldest = it;
          es.states.erase( itOldest );
        }
        es.nstates.store( es.states.size(), std::memory_order_relaxed );
      }
      char * errmsg = state->errmsg;
      char * errtype = state->errtype;
      strncpy(errmsg,msg,sizeof(state->errmsg)-1);
      strncpy(errtype,etype,sizeof(state->errtype)-1);
      //Ensure final null-char in case of very long input strings:
      errmsg[sizeof(state->errmsg)-1]='\0';
      errtype[sizeof(state->errtype)-1]='\0';
      const custom_error_handler_t handler = custom_error_handler.load();
      if ( handler )
        (*handler)(errtype,errmsg);
      if (!quietonerror) {
        NCRYSTAL_RAWOUT("NCrystal ERROR ["<<errtype<<"]: "<<errmsg<<'\n');
      }
      if (haltonerror) {
        NCRYSTAL_RAWOUT("NCrystal terminating due to ERROR\n");
        exit(1);
      }
    }

    void handleError(const std::exception &e) noexcept {
      const Error::Exception* nce = dynamic_cast<const Error::Exception*>(&e);
      if (nce) {
        setError(nce->what(),nce->getTypeName());
        return;
      }
      const std::runtime_error* stdrte = dynamic_cast<const std::runtime_error*>(&e);
      if (stdrte)
        setError(stdrte->what(),"std::runtime_error");
      else if ( dynamic_cast<const std::bad_alloc*>(&e) )
        setError("out of memory (std::bad_alloc)","std::bad_alloc");
      else
        setError(e.what(),"std::exception");
    }

    class RNGCWrapper final : public RNGStream {
      double (*m_rngfct)(void*);
      void * m_rngfctstate;
    public:
      constexpr RNGCWrapper(double (*rngfct)(void*),
                            void* rngfctstate) noexcept
        : m_rngfct(rngfct), m_rngfctstate(rngfctstate) {}
    protected:
      double actualGenerate() override { return m_rngfct(m_rngfctstate); }
    };

  }
  }
}

namespace ncc = NCrystal::NCCInterface;
namespace NC = NCrystal;

void ncrystal_seterrhandler(void (*handler)(char*,char*))
{
  ncc::custom_error_handler = handler;
}

int ncrystal_error(void)
{
  return ncc::currentErrorState() ? 1 : 0;
}

const char * ncrystal_lasterror(void)
{
  auto state = ncc::currentErrorState();
  return state ? state->errmsg : 0;
}

const char * ncrystal_lasterrortype(void)
{
  auto state = ncc::currentErrorState();
  return state ? state->errtype : 0;
}

void ncrystal_clearerror(void)
{
  auto& es = ncc::errorStates();
  NCRYSTAL_LOCK_GUARD(es.mtx);
  es.states.erase( ncc::currentThreadID() );
  es.nstates.store( es.states.size(), std::memory_order_relaxed );
}

int ncrystal_setquietonerror(int q)
{
  return ncc::quietonerror.exchange(q);
}

int ncrystal_sethaltonerror(int h)
{
  return ncc::haltonerror.exchange(h);
}

int ncrystal_valid(void* object)
{
  if (!object)
    return 0;
  void *& i = ncc::internal(object);
  return i ? 1 : 0;
}

#define NCCATCH catch (std::exception& e) { ncc::handleError(e); } \
  catch (...) { ncc::setError("<unknown>","unknown non-standard exception"); }

ncrystal_process_t ncrystal_cast_scat2proc(ncrystal_scatter_t s)
{
  try {
    ncc::extractWrapperImpl<ncc::Wrapped_Scatter>(s);//here just to check that input is valid
    return { s.internal };//not much to do!
  } NCCATCH;
  return {nullptr};
}

ncrystal_process_t ncrystal_cast_abs2proc(ncrystal_absorption_t a)
{
  try {
    ncc::extractWrapperImpl<ncc::Wrapped_Absorption>(a);//here just to check that input is valid
    return { a.internal };//not much to do!
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_cast_proc2scat(ncrystal_process_t p)
{
  try {
    if ( ncc::tryCastWrapper<ncc::Wrapped_Scatter>(p.internal) != nullptr )
      return { p.internal };//was indeed an upcasted scatter object
    ncc::extractProcess(p);//check input is valid process pointer at all
    return { nullptr };//incorrect type (probably absorption)
  } NCCATCH;
  return {nullptr};
}

ncrystal_absorption_t ncrystal_cast_proc2abs(ncrystal_process_t p)
{
  try {
    if ( ncc::tryCastWrapper<ncc::Wrapped_Absorption>(p.internal) != nullptr )
      return { p.internal };//was indeed an upcasted absorption object
    ncc::extractProcess(p);//check input is valid process pointer at all
    return { nullptr };//incorrect type (probably scatter)
  } NCCATCH;
  return {nullptr};
}

int ncrystal_refcount(void* addrhandle)
{
  auto o = ncc::internal(addrhandle);
  try {
    switch (ncc::extractObjectTypeID(o)) {
      case ncc::Wrapped_Info::object_typeid():       return static_cast<int>(ncc::forceCastWrapper<ncc::Wrapped_Info>(o).refCount());
      case ncc::Wrapped_Scatter::object_typeid():    return static_cast<int>(ncc::forceCastWrapper<ncc::Wrapped_Scatter>(o).refCount());
      case ncc::Wrapped_Absorption::object_typeid(): return static_cast<int>(ncc::forceCastWrapper<ncc::Wrapped_Absorption>(o).refCount());
      case ncc::Wrapped_AtomData::object_typeid():   return static_cast<int>(ncc::forceCastWrapper<ncc::Wrapped_AtomData>(o).refCount());
      default: ncc::throwInvalidHandleType("ncrystal_refcount");
    };
  } NCCATCH;
  return -999;
}

void ncrystal_ref(void* addrhandle)
{
  auto o = ncc::internal(addrhandle);
  try {
    switch (ncc::extractObjectTypeID(o)) {
      case ncc::Wrapped_Info::object_typeid():       return ncc::forceCastWrapper<ncc::Wrapped_Info>(o).ref();
      case ncc::Wrapped_Scatter::object_typeid():    return ncc::forceCastWrapper<ncc::Wrapped_Scatter>(o).ref();
      case ncc::Wrapped_Absorption::object_typeid(): return ncc::forceCastWrapper<ncc::Wrapped_Absorption>(o).ref();
      case ncc::Wrapped_AtomData::object_typeid():   return ncc::forceCastWrapper<ncc::Wrapped_AtomData>(o).ref();
      default: ncc::throwInvalidHandleType("ncrystal_ref");
    };
  } NCCATCH;
}

namespace NCRYSTAL_NAMESPACE {
  namespace NCCInterface {
    template<class TWrappedClass>
    void doUnref(void*o)
    {
      void*& handle_internal = ncc::internal(o);
      if (ncc::forceCastWrapper<TWrappedClass>(handle_internal).unref()) {
        //Object was deleted, invalidate handle:
        handle_internal = nullptr;
      }
    }
  }
}

void ncrystal_unref(void* addrhandle)
{
  try {
    switch (ncc::extractObjectTypeID(ncc::internal(addrhandle))) {
      case ncc::Wrapped_Info::object_typeid():       return ncc::doUnref<ncc::Wrapped_Info>(addrhandle);
      case ncc::Wrapped_Scatter::object_typeid():    return ncc::doUnref<ncc::Wrapped_Scatter>(addrhandle);
      case ncc::Wrapped_Absorption::object_typeid(): return ncc::doUnref<ncc::Wrapped_Absorption>(addrhandle);
      case ncc::Wrapped_AtomData::object_typeid():   return ncc::doUnref<ncc::Wrapped_AtomData>(addrhandle);
      default: ncc::throwInvalidHandleType("ncrystal_unref");
    };
  } NCCATCH;
}

void ncrystal_invalidate(void* o)
{
  if (!ncrystal_valid(o))
    return;
  ncc::internal(o) = 0;
}

int ncrystal_info_cquery( ncrystal_info_t ci, const char* key,
                          ncrystal_cqueryresult_t* res )
{
  try {
    if ( !res ) {
      ncc::setError("ncrystal_info_cquery: null result pointer","BadInput");
      return 0;
    }
    res->val_str[0] = '\0';
    for ( auto& e : res->val_dbl )
      e = 0.0;
    res->is_error = res->n_dbl = res->has_str = res->reserved_int = 0;
    res->reserved = nullptr;
    auto setStr = [res]( const std::string& s )
    {
      constexpr std::size_t nmax = sizeof(res->val_str) - 1;
      const std::size_t n = NC::ncmin( s.size(), nmax );
      std::memcpy( res->val_str, s.data(), n );
      res->val_str[n] = '\0';
      if ( s.size() > nmax && nmax >= 3 )
        std::memcpy( res->val_str + nmax - 3, "...", 3 );//truncated
    };
    auto setError = [res,&setStr]( const char* type, const char* msg )
    {
      setStr( std::string(type) + ": " + msg );
      res->is_error = 1;
      res->n_dbl = res->has_str = 0;
    };
    try {
      auto& info = ncc::extract(ci);
      const NC::StrView k( key ? key : "" );
      auto setDbls = [res]( std::initializer_list<double> l )
      {
        nc_assert_always( l.size() <= 12 );
        for ( auto v : l )
          res->val_dbl[res->n_dbl++] = v;
      };
      auto structInfo = [&info,&k]() -> const NC::StructureInfo&
      {
        if ( info->isMultiPhase() || !info->hasStructureInfo() )
          NCRYSTAL_THROW2(BadInput,"Structure information is not"
                          " available (needed for key \""<<k<<"\")");
        return info->getStructureInfo();
      };
      static const char * s_keys
        = "spacegroup,spacegroup_setting,lattice_abc,lattice_angles,"
          "cell_volume,n_positions,n_atoms_average,cell_numberdensity";
      if ( k == "list" ) {
        setStr( s_keys );
        res->has_str = 1;
      } else if ( k == "spacegroup" ) {
        setDbls( { double( structInfo().spacegroup ) } );
      } else if ( k == "spacegroup_setting" ) {
        const auto& si = structInfo();
        if ( !si.spacegroup_setting.has_value() )
          NCRYSTAL_THROW(BadInput,"Space group setting is not available");
        setDbls( { double( si.spacegroup_setting.value().get() ) } );
        setStr( NC::SpaceGroup( si.spacegroup_setting.value() ).toString() );
        res->has_str = 1;
      } else if ( k == "lattice_abc" ) {
        const auto& si = structInfo();
        setDbls( { si.lattice_a, si.lattice_b, si.lattice_c } );
      } else if ( k == "lattice_angles" ) {
        const auto& si = structInfo();
        setDbls( { si.alpha, si.beta, si.gamma } );
      } else if ( k == "cell_volume" ) {
        setDbls( { structInfo().volume } );
      } else if ( k == "n_positions" ) {
        setDbls( { double( structInfo().n_positions ) } );
      } else if ( k == "n_atoms_average" ) {
        setDbls( { structInfo().n_atoms_average } );
      } else if ( k == "cell_numberdensity" ) {
        const auto& si = structInfo();
        setDbls( { info->getNumberDensity().dbl() / si.n_atoms_average } );
      } else {
        NCRYSTAL_THROW2(BadInput,"Unknown key for ncrystal_info_cquery: \""
                        <<k<<"\" (the key \"list\" gives the supported"
                        " keys)");
      }
      return 1;
    } catch ( NC::Error::Exception& e ) {
      setError( e.getTypeName(), e.what() );
    } catch ( std::exception& e ) {
      setError( "Error", e.what() );
    }
  } catch (...) {
  }
  if ( res ) {
    res->is_error = 1;
    if ( res->val_str[0] == '\0' ) {
      static const char msg[] = "unknown error";
      std::memcpy( res->val_str, msg, sizeof(msg) );
    }
  }
  return 0;
}

int ncrystal_info_getstructure( ncrystal_info_t ci,
                                unsigned* spacegroup,
                                double* lattice_a, double* lattice_b, double* lattice_c,
                                double* alpha, double* beta, double* gamma,
                                double* volume, unsigned* n_atoms )
{
  //obsolete fct:
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_getstructure function is obsolete. Please use"
       " ncrystal_info_cquery instead (note that the last argument of"
       " ncrystal_info_getstructure is now the number of atom positions,"
       " and not the average number of atoms in case of partial occupancies).");
    auto& info = ncc::extract(ci);
    if (!info->hasStructureInfo())
      return 0;
    const NC::StructureInfo& si = info->getStructureInfo();
    *spacegroup = si.spacegroup;
    *lattice_a = si.lattice_a;
    *lattice_b = si.lattice_b;
    *lattice_c = si.lattice_c;
    *alpha = si.alpha;
    *beta = si.beta;
    *gamma = si.gamma;
    *volume = si.volume;
    *n_atoms = si.n_positions;//NB: Ignores occupancies!!!
    return 1;
  } NCCATCH;
  *spacegroup = 9999;
  *lattice_a = *lattice_b = *lattice_c = -1.0;
  *alpha = *beta = *gamma = *volume = -1.0;
  *n_atoms = 0;
  return 0;
}

double ncrystal_info_gettemperature( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->hasTemperature() ? info->getTemperature().get() : -1.0;
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_getxsectabsorption( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->getXSectAbsorption().dbl();
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_getxsectfree( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->getXSectFree().dbl();
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_getdensity( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->getDensity().dbl();
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_getnumberdensity( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->getNumberDensity().dbl();
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_getsld( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->getSLD().dbl();
  } NCCATCH;
  return -1.0;
}

int ncrystal_info_getstateofmatter( ncrystal_info_t ih )
{
  try {
    return static_cast<int>(ncc::extract(ih)->stateOfMatter());
  } NCCATCH;
  return -1;
}

double ncrystal_info_braggthreshold( ncrystal_info_t ci )
{
  try {
    auto bt = ncc::extract(ci)->getBraggThreshold();
    return bt.has_value() ? bt.value().dbl() : -1.0;
  } NCCATCH;
  return -1.0;
}

int ncrystal_info_hklinfotype( ncrystal_info_t nfo )
{
  try {
    return NC::enumAsInt( ncc::extract(nfo)->hklInfoType() );
  } NCCATCH;
  return -1;
}

int ncrystal_info_nhkl( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->hasHKLInfo() ? info->hklList().size() : -1;
  } NCCATCH;
  return -1;
}

double ncrystal_info_hkl_dlower( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->hasHKLInfo() ? info->hklDLower() : -1.0;
  } NCCATCH;
  return -1.0;
}

double ncrystal_info_hkl_dupper( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    return info->hasHKLInfo() ? info->hklDUpper() : -1.0;
  } NCCATCH;
  return -1.0;
}

void ncrystal_info_gethkl( ncrystal_info_t ci, int idx,
                           int* h, int* k, int* l, int* multiplicity,
                           double * dspacing, double* fsquared )
{
  try {
    auto& info = ncc::extract(ci);
    auto& hklList = info->hklList();
    NC::HKLList::const_iterator it = std::next(hklList.begin(),idx);
    nc_assert(it<hklList.end());
    *h = it->hkl.h;
    *k = it->hkl.k;
    *l = it->hkl.l;
    *multiplicity = it->multiplicity;
    *dspacing = it->dspacing;
    *fsquared = it->fsquared;
    return;
  } NCCATCH;
  *h = *k = *l = *multiplicity = -9999;
  *dspacing = *fsquared = -1.0;
}

void ncrystal_info_gethkl_allindices( ncrystal_info_t nfo, int idx,
                                      int* h, int* k, int* l )
{
  try {
    h[0] = k[0] = l[0] = 0;//signature for not possible
    auto& info = ncc::extract(nfo);
    auto& hklList = info->hklList();
    nc_assert( idx >= 0 && static_cast<std::size_t>(idx) < hklList.size() );
    nc_assert( info != nullptr );
    auto res = NC::ExpandHKLHelper( *info );
    for ( auto& e : res.expand( hklList, static_cast<std::size_t>(idx) ) ) {
      *h++ = e.h;
      *k++ = e.k;
      *l++ = e.l;
    }
    return;
  } NCCATCH;
  h[0] = k[0] = l[0] = 0;
}

unsigned ncrystal_info_ndyninfo( ncrystal_info_t ci )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_ndyninfo function is obsolete and should no"
       " longer be used.");
    return static_cast<unsigned>(ncc::extract(ci)->getDynamicInfoList().size());
  } NCCATCH;
  return 0;
}


void ncrystal_dyninfo_base( ncrystal_info_t ci,
                            unsigned idyninfo,
                            double* fraction,
                            unsigned* atomdataindex,
                            double* temperature,
                            unsigned* ditypeid )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_dyninfo_base function is obsolete and should no"
       " longer be used.");
    auto& di = ncc::extract(ci)->getDynamicInfoList().at(idyninfo);
    *fraction = di->fraction();
    *temperature = di->temperature().dbl();
    *atomdataindex = di->atom().index.get();
    if (dynamic_cast<const NC::DI_Sterile*>(di.get()))
      *ditypeid = 0;
    else if (dynamic_cast<const NC::DI_FreeGas*>(di.get()))
      *ditypeid = 1;
    else if (dynamic_cast<const NC::DI_ScatKnlDirect*>(di.get()))
      *ditypeid = 2;
    else if (dynamic_cast<const NC::DI_VDOS*>(di.get()))
      *ditypeid = 3;
    else if (dynamic_cast<const NC::DI_VDOSDebye*>(di.get()))
      *ditypeid = 4;
    else
      *ditypeid = 99;
    return;
  } NCCATCH;
  *fraction = *temperature = -1.0;
  *atomdataindex = *ditypeid = 0;
}

void ncrystal_raw_vdos2gn( const double* vdos_egrid,
                           const double* vdos_density,
                           unsigned vdos_egrid_npts,
                           unsigned vdos_density_npts,
                           double scattering_xs,
                           double mass_amu,
                           double temperature,
                           unsigned nvalue,
                           double* res_gn_xmin,
                           double* res_gn_xmax,
                           unsigned* res_gn_npts,
                           double** res_gn_vals )
{
  try {
    *res_gn_xmin = 0.0;
    *res_gn_xmax = 0.0;
    *res_gn_npts = 0;
    *res_gn_vals = nullptr;
    auto vdosData = NC::VDOS::createVDOSDataFromRaw(
      NC::VectD( vdos_egrid, vdos_egrid + vdos_egrid_npts ),
      NC::VectD( vdos_density, vdos_density + vdos_density_npts ),
      NC::Temperature{ temperature }, NC::SigmaBound{ scattering_xs },
      NC::AtomMass{ mass_amu } );
    NC::VDOS::VDOSEval vdosEval( vdosData );
    NC::VDOS::VDOSGn vdosGn( vdosEval );
    NC::VDOS::VDOSGn::Order order{nvalue};
    vdosGn.growMaxOrder( order );
    auto xrange = vdosGn.eRange( order );
    const auto& y =  vdosGn.getRawSpectrum( order );
    auto ny = static_cast<unsigned>( y.size() );
    double * arr_y = new double[ny];
    std::copy( y.begin(), y.end(), arr_y );
    *res_gn_xmin = xrange.first;
    *res_gn_xmax = xrange.second;
    *res_gn_npts = ny;
    *res_gn_vals = arr_y;
  } NCCATCH;
}

void ncrystal_raw_vdos2knl( const double*, const double*, unsigned, unsigned,
                            double, double, double, unsigned,
                            double (*)( unsigned ), unsigned* nalpha,
                            unsigned* nbeta, double** alpha, double** beta,
                            double** sab )
{
  *nalpha = *nbeta = 0;
  *alpha = *beta = *sab = nullptr;
  try {
    NCRYSTAL_THROW(LogicError,"The ncrystal_raw_vdos2knl function is"
                   " obsolete and should no longer be used.");
  } NCCATCH;
}

void ncrystal_raw_vdos2kernel( const double*, const double*, unsigned,
                               unsigned, double, double, double, unsigned,
                               double (*)( unsigned ), unsigned* nalpha,
                               unsigned* nbeta, double** alpha, double** beta,
                               double** sab, double, double* suggested_emax )
{
  *nalpha = *nbeta = 0;
  *alpha = *beta = *sab = nullptr;
  *suggested_emax = 0.0;
  try {
    NCRYSTAL_THROW(LogicError,"The ncrystal_raw_vdos2kernel function is"
                   " obsolete and should no longer be used.");
  } NCCATCH;
}

void ncrystal_dealloc_doubleptr( double* arr )
{
  //NB: Important that the memory was acquired with "new double[N]"
  delete[] arr;
}

void ncrystal_dyninfo_extract_scatknl( ncrystal_info_t,
                                       unsigned, unsigned,
                                       double * suggestedEmax,
                                       unsigned* negrid,
                                       unsigned* nalpha,
                                       unsigned* nbeta,
                                       const double** egrid,
                                       const double** alphagrid,
                                       const double** betagrid,
                                       const double** sab )
{
  *suggestedEmax = -1.0;
  *negrid = *nalpha = *nbeta = 0;
  *egrid = *alphagrid = *betagrid = *sab = nullptr;
  try {
    NCRYSTAL_THROW(LogicError,"The ncrystal_dyninfo_extract_scatknl function"
                   " is obsolete and should no longer be used.");
  } NCCATCH;
}

void ncrystal_dyninfo_extract_vdos( ncrystal_info_t ci,
                                    unsigned idyninfo,
                                    double * egridMin,
                                    double * egridMax,
                                    unsigned * vdos_ndensity,
                                    const double ** vdos_density )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_dyninfo_extract_vdos function is obsolete and should no"
       " longer be used.");
    auto& di = ncc::extract(ci)->getDynamicInfoList().at(idyninfo);
    nc_assert_always(!!di);
    auto di_vdos = dynamic_cast<const NC::DI_VDOS*>(di.get());
    if (di_vdos) {
      const auto& vdosData = di_vdos->vdosData();
      const auto& v_egrid = vdosData.vdos_egrid();
      const auto& v_density = vdosData.vdos_density();
      nc_assert_always(v_density.size()<=std::numeric_limits<unsigned>::max());
      *egridMin = v_egrid.first;
      *egridMax = v_egrid.second;
      *vdos_ndensity = static_cast<unsigned>(v_density.size());
      *vdos_density = &v_density[0];
    } else {
      static const double dummy[1] = { 0.0 };//avoid pointing to invalid mem
      *egridMin = 0;
      *egridMax = 0;
      *vdos_ndensity = 0;
      *vdos_density = &dummy[0];
    }
    return;
  } NCCATCH;
  *egridMin = *egridMax = -1;
  *vdos_ndensity = 0;
  *vdos_density = nullptr;
}

void ncrystal_dyninfo_extract_vdos_input( ncrystal_info_t ci,
                                          unsigned idyninfo,
                                          unsigned* vdos_negrid,
                                          const double ** vdos_egrid,
                                          unsigned* vdos_ndensity,
                                          const double ** vdos_density )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_dyninfo_extract_vdos_input function is obsolete and should no"
       " longer be used.");
    auto& di = ncc::extract(ci)->getDynamicInfoList().at(idyninfo);
    nc_assert_always(!!di);
    auto di_vdos = dynamic_cast<const NC::DI_VDOS*>(di.get());
    static const double dummy[1] = { 0.0 };//avoid pointing to invalid mem
    *vdos_negrid = 0;
    *vdos_ndensity = 0;
    *vdos_egrid = &dummy[0];
    *vdos_density = &dummy[0];
    if (di_vdos) {
      const NC::VectD& egrid = di_vdos->vdosOrigEgrid();
      const NC::VectD& density = di_vdos->vdosOrigDensity();
      nc_assert_always(density.size()<=std::numeric_limits<unsigned>::max());
      if ( !egrid.empty() && !density.empty() ) {
        *vdos_egrid = &egrid[0];
        *vdos_density = &density[0];
        *vdos_negrid = static_cast<unsigned>(egrid.size());
        *vdos_ndensity = static_cast<unsigned>(density.size());
      }
    }
    return;
  } NCCATCH;
  *vdos_negrid = *vdos_ndensity = 0;
  *vdos_egrid = *vdos_density = nullptr;
}

void ncrystal_dyninfo_extract_vdosdebye( ncrystal_info_t ci,
                                         unsigned idyninfo,
                                         double * debye_temp )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_dyninfo_extract_vdosdebye function is obsolete and should no"
       " longer be used.");
    auto& di = ncc::extract(ci)->getDynamicInfoList().at(idyninfo);
    nc_assert_always(!!di);
    auto di_vdosdebye = dynamic_cast<const NC::DI_VDOSDebye*>(di.get());
    *debye_temp = di_vdosdebye ? di_vdosdebye->debyeTemperature().dbl() : 0.0;
    return;
  } NCCATCH;
  *debye_temp = -1.0;
}


double ncrystal_info_dspacing_from_hkl( ncrystal_info_t ci, int h, int k, int l )
{
  try {
    return ncc::extract(ci)->dspacingFromHKL(h,k,l);
  } NCCATCH;
  return -1.0;
}

double ncrystal_wl2ekin( double wl )
{
  return NC::wl2ekin(wl);//doesn't throw
}

double ncrystal_ekin2wl( double ekin )
{
  return NC::ekin2wl(ekin);//doesn't throw
}

int ncrystal_isnonoriented(ncrystal_process_t o)
{
  try {
    return ncc::extractProcess(o).isOriented() ? 0 : 1;
  } NCCATCH;
  return 0;
}

const char * ncrystal_name(ncrystal_process_t o)
{
  try {
    return ncc::extractProcess(o).name();
  } NCCATCH;
  return 0;
}

void ncrystal_domain( ncrystal_process_t o,
                      double* ekin_low, double* ekin_high)
{
  try {
    auto domain = ncc::extractProcess(o).domain();
    *ekin_low = domain.elow.get();
    *ekin_high = domain.ehigh.get();
    return;
  } NCCATCH;
  *ekin_low = *ekin_high = -1.0;
}

void ncrystal_crosssection( ncrystal_process_t o, double ekin, const double (*direction)[3], double* result)
{
  try {
    *result = ncc::extractProcess(o).crossSection( NC::NeutronEnergy{ekin}, NC::NeutronDirection{*direction} ).get();
    return;
  } NCCATCH;
  *result = -1.0;
}

void ncrystal_crosssection_nonoriented( ncrystal_process_t o, double ekin, double* result)
{
  try {
    *result = ncc::extractProcess(o).crossSectionIsotropic( NC::NeutronEnergy{ekin} ).get();
    return;
  } NCCATCH;
  *result = -1.0;
}

void ncrystal_crosssection_nonoriented_many( ncrystal_process_t o,
                                             const double * ekin,
                                             unsigned long n_ekin,
                                             unsigned long repeat,
                                             double* results )
{
  //Obsolete variant (unsigned long always fits in size_t):
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_crosssection_nonoriented_many function is obsolete."
       " Please use the ncrystal_crosssection_nonoriented_many_sz"
       " function instead.");
  } NCCATCH;
  ncrystal_crosssection_nonoriented_many_sz( o, ekin, n_ekin, repeat, results );
}

void ncrystal_crosssection_nonoriented_many_sz( ncrystal_process_t o,
                                                const double * ekin,
                                                std::size_t n_ekin,
                                                std::size_t repeat,
                                                double* results )
{
  std::size_t repeat_orig = repeat;
  double* results_orig = results;
  try {
    auto& process = ncc::extractProcess(o);
    while (repeat--) {
      for (std::size_t i = 0; i < n_ekin; ++i)
        *results++ = process.crossSectionIsotropic(NC::NeutronEnergy{ekin[i]}).get();
    }
    return;
  } NCCATCH;
  while (repeat_orig--) {
    for (std::size_t i = 0; i < n_ekin; ++i)
      *results_orig++ = -1.0;
  }
}

void ncrystal_samplescatterisotropic( ncrystal_scatter_t o,
                                      double ekin,
                                      double* ekin_final,
                                      double* cos_scat_angle )
{
  try {
    auto& sc = ncc::extract(o);
    auto outcome = sc.sampleScatterIsotropic( NC::NeutronEnergy{ekin} );
    *ekin_final = outcome.ekin.dbl();
    *cos_scat_angle = outcome.mu.dbl();
    return;
  } NCCATCH;
  *ekin_final = -1.0;
  *cos_scat_angle = -999;
}

void ncrystal_samplescatter( ncrystal_scatter_t o,
                             double ekin,
                             const double (*direction)[3],
                             double* ekin_final,
                             double (*direction_final)[3] )
{
  try {
    auto& sc = ncc::extract(o);
    auto outcome = sc.sampleScatter(NC::NeutronEnergy{ekin}, NC::NeutronDirection{*direction} );
    *ekin_final = outcome.ekin.dbl();
    outcome.direction.applyTo(*direction_final);
    return;
  } NCCATCH;
  *ekin_final = -1.0;
  (*direction_final)[0] = (*direction_final)[1] = (*direction_final)[2] = 0.0;
}

void ncrystal_samplescatter_rs( double (*rngfct)(void*),
                                void* rngfctstate,
                                ncrystal_scatter_t o,
                                double ekin,
                                const double (*direction)[3],
                                double* ekin_final,
                                double (*direction_final)[3] )
{
  try {
    auto& sc_o = ncc::extract(o);
    const auto& sc = sc_o.underlying();
    auto& cacheptr = sc_o.underlyingCachePtr();
    ncc::RNGCWrapper rngwrap( rngfct, rngfctstate );
    auto outcome = sc.sampleScatter( cacheptr,
                                     rngwrap,
                                     NC::NeutronEnergy{ekin},
                                     NC::NeutronDirection{*direction} );
    *ekin_final = outcome.ekin.dbl();
    outcome.direction.applyTo(*direction_final);
    return;
  } NCCATCH;
  *ekin_final = -1.0;
  (*direction_final)[0] = (*direction_final)[1] = (*direction_final)[2] = 0.0;
}

void ncrystal_samplescatterisotropic_many( ncrystal_scatter_t o,
                                           const double * ekin,
                                           unsigned long n_ekin,
                                           unsigned long repeat,
                                           double* results_ekin,
                                           double* results_cos_scat_angle )
{
  //Obsolete variant (unsigned long always fits in size_t):
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_samplescatterisotropic_many function is obsolete."
       " Please use the ncrystal_samplescatterisotropic_many_sz"
       " function instead.");
  } NCCATCH;
  ncrystal_samplescatterisotropic_many_sz( o, ekin, n_ekin, repeat,
                                           results_ekin, results_cos_scat_angle );
}

void ncrystal_samplescatterisotropic_many_sz( ncrystal_scatter_t o,
                                              const double * ekin,
                                              std::size_t n_ekin,
                                              std::size_t repeat,
                                              double* results_ekin,
                                              double* results_cos_scat_angle )
{
  std::size_t repeat_orig = repeat;
  double* results_ekin_orig = results_ekin;
  double* results_cos_scat_angle_orig = results_cos_scat_angle;
  try {
    auto& sc = ncc::extract(o);
#if 0
    while (repeat--) {
      for (std::size_t i = 0; i < n_ekin; ++i) {
        auto outcome = sc.sampleScatterIsotropic(NC::NeutronEnergy{ekin[i]});
        *results_ekin++ = outcome.ekin.dbl();
        *results_cos_scat_angle++ = outcome.mu.dbl();
      }
    }
    return;
#endif
    //Note, to keep the cacheptrs "warm", it is better to do all the scatterings
    //at a given energy at once (although the output array will be accessed in
    //strides rather than contiguously which is also not great if repeat would
    //be a very large number):
    for (std::size_t i = 0; i < n_ekin; ++i ) {
      NC::NeutronEnergy ekinobj{ ekin[i] };
      for (std::size_t irepeat = 0; irepeat < repeat; ++irepeat ) {
        auto outcome = sc.sampleScatterIsotropic( ekinobj );
        auto idx = irepeat * n_ekin + i;
        nc_assert_always( idx < repeat * n_ekin );
        results_ekin[ idx ] = outcome.ekin.dbl();
        results_cos_scat_angle[ idx ] = outcome.mu.dbl();
      }
    }
    return;
  } NCCATCH;
  //non-halting-error, invalidate all output:
  while (repeat_orig--) {
    for (std::size_t i = 0; i < n_ekin; ++i) {
      *results_ekin_orig++ = -1.0;
      *results_cos_scat_angle_orig++ = -999.0;
    }
  }
}

void ncrystal_samplescatter_many( ncrystal_scatter_t o,
                                  double ekin,
                                  const double (*direction)[3],
                                  unsigned long repeat,
                                  double* results_ekin,
                                  double * results_dirx,
                                  double * results_diry,
                                  double * results_dirz )
{
  //Obsolete variant (unsigned long always fits in size_t):
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_samplescatter_many function is obsolete."
       " Please use the ncrystal_samplescatter_many_sz"
       " function instead.");
  } NCCATCH;
  ncrystal_samplescatter_many_sz( o, ekin, direction, repeat, results_ekin,
                                  results_dirx, results_diry, results_dirz );
}

void ncrystal_samplescatter_many_sz( ncrystal_scatter_t o,
                                     double ekin,
                                     const double (*direction)[3],
                                     std::size_t repeat,
                                     double* results_ekin,
                                     double * results_dirx,
                                     double * results_diry,
                                     double * results_dirz )
{
  std::size_t repeat_orig = repeat;
  double* results_ekin_orig = results_ekin;
  double* results_dirx_orig = results_dirx;
  double* results_diry_orig = results_diry;
  double* results_dirz_orig = results_dirz;
  try {
    NC::NeutronDirection dir{ *direction };
    auto& sc = ncc::extract(o);
    while (repeat--) {
      auto outcome = sc.sampleScatter(NC::NeutronEnergy{ekin}, dir);
      *results_ekin++ = outcome.ekin.dbl();
      *results_dirx++ = outcome.direction[0];
      *results_diry++ = outcome.direction[1];
      *results_dirz++ = outcome.direction[2];
    }
    return;
  } NCCATCH;
  //non-halting-error, invalidate all output:
  while (repeat_orig--) {
    *results_ekin_orig++ = -1.0;
    *results_dirx_orig++ = 0.0;
    *results_diry_orig++ = 0.0;
    *results_dirz_orig++ = 0.0;
  }

}

void ncrystal_genscatter_nonoriented( ncrystal_scatter_t o, double ekin, double* result_angle, double* result_dekin )
{
  //obsolete fct:
  *result_angle = -999.0;
  *result_dekin = -999.0;
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_genscatter_nonoriented function is obsolete. Please use"
       " the ncrystal_samplescatterisotropic function instead.");
    auto& sc = ncc::extract(o);
    auto outcome = sc.sampleScatterIsotropic( NC::NeutronEnergy{ekin} );
    *result_dekin = outcome.ekin.get() - ekin;
    *result_angle = std::acos(outcome.mu.get());
    return;
  } NCCATCH;
}

void ncrystal_genscatter_nonoriented_many( ncrystal_scatter_t o,
                                           const double * ekin,
                                           unsigned long n_ekin,
                                           unsigned long repeat,
                                           double* results_angle,
                                           double* results_dekin )
{
  //obsolete fct:
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_genscatter_nonoriented_many function is obsolete."
       " Please use the ncrystal_samplescatterisotropic_many_sz"
       " function instead.");
    auto& sc = ncc::extract(o);
    while (repeat--) {
      for (unsigned long i = 0; i < n_ekin; ++i) {
        auto outcome = sc.sampleScatterIsotropic(NC::NeutronEnergy{ekin[i]});
        *results_dekin++ = outcome.ekin.get() - ekin[i];
        *results_angle++ = std::acos(outcome.mu.get());
      }
    }
    return;
  } NCCATCH;
  //nb: should set everything to some dummy values here, but the fct is obsolete anyway...
}

void ncrystal_genscatter_many( ncrystal_scatter_t o,
                               double ekin,
                               const double (*indir)[3],
                               unsigned long repeat,
                               double * results_dirx,
                               double * results_diry,
                               double * results_dirz,
                               double * results_dekin )
{
  //obsolete fct:
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_genscatter_many function is obsolete."
       " Please use the ncrystal_samplescatter_many"
       " function instead.");
    NC::NeutronDirection dir{ *indir };
    auto& sc = ncc::extract(o);
    while (repeat--) {
      auto outcome = sc.sampleScatter(NC::NeutronEnergy{ekin}, dir);
      *results_dekin++ = outcome.ekin.get() - ekin;
      *results_dirx++ = outcome.direction[0];
      *results_diry++ = outcome.direction[1];
      *results_dirz++ = outcome.direction[2];
    }
    return;
  } NCCATCH;
  //nb: should set everything to some dummy values here, but the fct is obsolete anyway...
}

void ncrystal_genscatter( ncrystal_scatter_t o, double ekin, const double (*direction)[3],
                          double (*result_direction)[3], double* result_deltaekin )
{
  //obsolete fct.
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_genscatter function is obsolete."
       " Please use the ncrystal_samplescatter"
       " function instead.");
    auto& sc = ncc::extract(o);
    auto outcome = sc.sampleScatter(NC::NeutronEnergy{ekin}, NC::NeutronDirection{*direction} );
    *result_deltaekin = outcome.ekin.get() - ekin;
    outcome.direction.applyTo(*result_direction);
    return;
  } NCCATCH;
  (*result_direction)[0] = (*result_direction)[1] = (*result_direction)[2] = 0.0;
  *result_deltaekin = 0.0;
}

int ncrystal_info_hasatompos( ncrystal_info_t ci_t ) {
  //obsolete fct:
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_hasatompos function is obsolete and should no"
       " longer be used.");
    return int(ncc::extract(ci_t)->hasAtomInfo());
  } NCCATCH;
  return 0;
}

int ncrystal_info_hasanydebyetemp( ncrystal_info_t ci_t )
{
  //obsolete fct:
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_hasanydebyetemp function is obsolete and should no"
       " longer be used.");
    return int(ncc::extract(ci_t)->hasAtomDebyeTemp());
  } NCCATCH;
  return 0;
}

double ncrystal_info_getglobaldebyetemp( ncrystal_info_t ci )
{
  //obsolete fct.
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_getglobaldebyetemp function is obsolete."
       " Please stop using it.");
    ncc::extract(ci);//trigger type checking
    return -1.0;//Always return "n/a" now
  } NCCATCH;
  return -1.0;
}
double ncrystal_info_getdebyetempbyelement( ncrystal_info_t ci,
                                            unsigned atomdataindex )
{
  //obsolete fct
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_getdebyetempbyelement function is obsolete."
       " Please stop using it.");
    NC::AtomIndex idx{atomdataindex};
    for ( auto& ai : ncc::extract(ci)->getAtomInfos() ) {
      if ( ai.indexedAtomData().index == idx )
        return ai.debyeTemp().has_value() ? ai.debyeTemp().value().dbl() : -1.0;
    }
  } NCCATCH;
  return -1.0;
}

void ncrystal_multicreate_direct( const char* data,
                                  const char* dataType,
                                  const char* cfg_params,
                                  ncrystal_info_t* h_i,
                                  ncrystal_scatter_t* h_s,
                                  ncrystal_absorption_t* h_a )
{
  try{
    if (h_i)
      h_i->internal = nullptr;
    if (h_s)
      h_s->internal = nullptr;
    if (h_a)
      h_a->internal = nullptr;
    auto cfg = NC::MatCfg::createFromRawData( std::string(data),
                                              std::string(cfg_params?cfg_params:""),
                                              std::string(dataType?dataType:"") );
    if ( h_i )
      *h_i = ncc::createNewCHandle<ncc::Wrapped_Info>( NC::createInfo(cfg) );
    if ( h_s )
      *h_s = ncc::createNewCHandle<ncc::Wrapped_Scatter>( NC::createScatter(cfg) );
    if ( h_a )
      *h_a = ncc::createNewCHandle<ncc::Wrapped_Absorption>( NC::createAbsorption(cfg) );
  } NCCATCH;

}

int ncrystal_info_nphases( ncrystal_info_t ih )
{
  try {
    return static_cast<int>(ncc::extract(ih)->getPhases().size());
  } NCCATCH;
  return -1;
}

ncrystal_info_t ncrystal_info_getphase( ncrystal_info_t ih, int iphase, double* fraction )
{
  *fraction = -1.0;
  try {
    const auto& ph = ncc::extract(ih)->getPhases().at(iphase);
    *fraction = ph.first;
    return ncc::createNewCHandle<ncc::Wrapped_Info>( ph.second );
  } NCCATCH;
  *fraction = -1.0;
  return {nullptr};
}

ncrystal_info_t ncrystal_create_info( const char * cfgstr )
{
  try {
    return ncc::createNewCHandle<ncc::Wrapped_Info>( NC::createInfo(cfgstr) );
  } NCCATCH;
  return {nullptr};
}

double ncrystal_decodecfg_packfact( const char * cfgstr )
{
  //Obsolete, returns 1 (but we still decode the cfgstr just to help the user
  //catch errors).
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_decodecfg_packfact function is obsolete"
       " and now always returns 1.0. Please stop using it"
       " and instead emulate a packing factor in the "
       "cfg-string with a parameter like \";density=0.6x\".");
    NC::MatCfg cfg(cfgstr);
    (void)cfg;
    return 1.0;
  } NCCATCH;
  return 1.0;
}

unsigned ncrystal_decodecfg_vdoslux( const char * cfgstr )
{
  try {
    //obsolete fct:
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_decodecfg_vdoslux function is obsolete. Please use the"
       " [\"matcfg\",\"decode\",CFGSTR] JSON query instead.");
    NC::MatCfg cfg(cfgstr);
    return cfg.get_vdoslux();
  } NCCATCH;
  return 999;
}

ncrystal_scatter_t ncrystal_create_scatter( const char * cfgstr )
{
  try {
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>( NC::createScatter(cfgstr) );
  } NCCATCH;
  return {nullptr};
}

ncrystal_absorption_t ncrystal_clone_absorption( ncrystal_absorption_t ah )
{
  try {
    auto& absn = ncc::extract(ah);
    return ncc::createNewCHandle<ncc::Wrapped_Absorption>(absn.clone());
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_clone_scatter( ncrystal_scatter_t sh )
{
  try {
    auto& sc = ncc::extract(sh);
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>(sc.clone());
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_clone_scatter_rngbyidx64( ncrystal_scatter_t sh,
                                                     unsigned long idx_hi,
                                                     unsigned long idx_lo )
{
  try {
    auto& sc = ncc::extract(sh);
    const auto idx = ncc::combineHiLo32( idx_hi, idx_lo );
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>(sc.cloneByIdx(NC::RNGStreamIndex{idx}));
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_clone_scatter_rngbyidx( ncrystal_scatter_t sh, unsigned long rngstreamidx )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_clone_scatter_rngbyidx function is obsolete"
       " and for now simply redirects to"
       " ncrystal_clone_scatter_rngbyidx64(). Please stop using it"
       " and instead call ncrystal_clone_scatter_rngbyidx64() directly.");
    auto& sc = ncc::extract(sh);
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>(sc.cloneByIdx(NC::RNGStreamIndex{(uint64_t)rngstreamidx}));
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_clone_scatter_rngforcurrentthread( ncrystal_scatter_t sh )
{
  try {
    auto& sc = ncc::extract(sh);
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>(sc.cloneForCurrentThread());
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_create_scatter_builtinrng64( const char * cfgstr,
                                                        unsigned long seed_hi,
                                                        unsigned long seed_lo )
{
  try {
    auto rng = NC::createBuiltinRNG( ncc::combineHiLo32( seed_hi, seed_lo ) );
    auto rngproducer = NC::makeSO<NC::RNGProducer>( rng );
    auto pp = NC::FactImpl::createScatter(cfgstr);
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>( NC::Scatter(std::move(rngproducer), std::move(rng),std::move(pp)));
  } NCCATCH;
  return {nullptr};
}

ncrystal_scatter_t ncrystal_create_scatter_builtinrng( const char * cfgstr, unsigned long seed )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_create_scatter_builtinrng function is obsolete"
       " and for now simply redirects to"
       " ncrystal_create_scatter_builtinrng64(). Please stop using it"
       " and instead call ncrystal_create_scatter_builtinrng64() directly.");
    auto rng = NC::createBuiltinRNG( static_cast<uint64_t>(seed) );
    auto rngproducer = NC::makeSO<NC::RNGProducer>( rng );
    auto pp = NC::FactImpl::createScatter(cfgstr);
    return ncc::createNewCHandle<ncc::Wrapped_Scatter>( NC::Scatter(std::move(rngproducer), std::move(rng),std::move(pp)));
  } NCCATCH;
  return {nullptr};
}

ncrystal_absorption_t ncrystal_create_absorption( const char * cfgstr )
{
  try {
    return ncc::createNewCHandle<ncc::Wrapped_Absorption>( NC::createAbsorption(cfgstr) );
  } NCCATCH;
  return {nullptr};
}

void ncrystal_clear_caches(void)
{
  try {
    NC::clearCaches();
  } NCCATCH;
}

void ncrystal_clear_info_caches(void)
{
  //obsolete, now simply redirects to ncrystal_clear_caches.
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_clear_info_caches function is obsolete"
       " and for now simply redirects to"
       " ncrystal_clear_caches(). Please stop using it"
       " and instead call ncrystal_clear_caches() directly.");
  } NCCATCH;
  ncrystal_clear_caches();
}

int ncrystal_has_factory( const char* name )
{
  try {
    if (NC::FactImpl::hasInfoFactory(name))
      return 1;
    if (NC::FactImpl::hasScatterFactory(name))
      return 1;
    if (NC::FactImpl::hasAbsorptionFactory(name))
      return 1;
    if (NC::FactImpl::hasTextDataFactory(name))
      return 1;
  } NCCATCH;
  return 0;
}

int ncrystal_version(void)
{
  return NCRYSTAL_VERSION;
}

const char * ncrystal_version_str(void)
{
  return NCRYSTAL_VERSION_STR;
}

unsigned ncrystal_info_natominfo( ncrystal_info_t ci_t )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_natominfo function is obsolete and should no"
       " longer be used.");
    auto& info = ncc::extract(ci_t);
    if (!info->hasAtomInfo())
      return 0;
    return static_cast<unsigned>(info->getAtomInfos().size());
  } NCCATCH;
  return 0;
}

int ncrystal_info_hasatommsd( ncrystal_info_t ci_t )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_hasatommsd function is obsolete and should no"
       " longer be used.");
    return int(ncc::extract(ci_t)->hasAtomMSD());
  } NCCATCH;
  return 0;
}

int ncrystal_info_hasatomdebyetemp( ncrystal_info_t ci_t )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_hasatomdebyetemp function is obsolete and should no"
       " longer be used.");
    return int(ncc::extract(ci_t)->hasAtomDebyeTemp());
  } NCCATCH;
  return 0;
}

int ncrystal_info_hasdebyetemp( ncrystal_info_t ci_t )
{
  //alias
  return ncrystal_info_hasatomdebyetemp(ci_t);
}

void ncrystal_info_getatominfo( ncrystal_info_t ci, unsigned iatom,
                                unsigned* atomdataindex,
                                unsigned* number_per_unit_cell,
                                double* debye_temp, double* msd )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_getatominfo function is obsolete and should no"
       " longer be used.");
    auto& info = ncc::extract(ci);
    auto& atominfos = info->getAtomInfos();
    if ( iatom >= atominfos.size() )
      NCRYSTAL_THROW(BadInput,"ncrystal_info_getatominfo iatom is out of bounds");
    const NC::AtomInfo& ai = atominfos.at(iatom);
    *atomdataindex = ai.atom().index.get();
    *number_per_unit_cell = ai.numberOfPositions();
    if ( ai.debyeTemp().has_value() )
      *debye_temp = ai.debyeTemp().value().dbl();
    else
      *debye_temp = 0.0;
    *msd = ai.msd().value_or(0.0);
    return;
  } NCCATCH;

  *atomdataindex = *number_per_unit_cell = 0;
  *debye_temp = *msd = -1.0;
}

void ncrystal_info_getatompos( ncrystal_info_t ci,
                               unsigned iatom, unsigned ipos,
                               double* x, double* y, double* z )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_getatompos function is obsolete and should no"
       " longer be used.");
    auto& info = ncc::extract(ci);
    auto& atominfos = info->getAtomInfos();
    if ( iatom >= atominfos.size() )
      NCRYSTAL_THROW(BadInput,"ncrystal_info_getatompos iatom is out of bounds");
    const NC::AtomInfo& ai = atominfos.at(iatom);
    const auto& poslist = ai.unitCellPositions();
    nc_assert( !poslist.empty() );//AtomInfo constructor forbids this
    if ( ! ( ipos < poslist.size() ) )
      NCRYSTAL_THROW(BadInput,"ncrystal_info_getatompos ipos is out of bounds");
    const auto& pos = poslist[ipos];
    *x = pos[0];
    *y = pos[1];
    *z = pos[2];
    return;
  } NCCATCH;
  *x = *y = *z = -999.0;
}

unsigned ncrystal_info_ncustomsections( ncrystal_info_t ci )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_ncustomsections function is obsolete and should no"
       " longer be used.");
    return static_cast<unsigned>( ncc::extract(ci)->getAllCustomSections().size() );
  } NCCATCH;
  return 0;
}

const char* ncrystal_info_customsec_name( ncrystal_info_t ci, unsigned isection )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_customsec_name function is obsolete and should no"
       " longer be used.");
    return ncc::extract(ci)->getAllCustomSections().at(isection).first.c_str();
  } NCCATCH;
  return "";
}

unsigned ncrystal_info_customsec_nlines( ncrystal_info_t ci, unsigned isection )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_customsec_nlines function is obsolete and should no"
       " longer be used.");
    return static_cast<unsigned>( ncc::extract(ci)->getAllCustomSections().at(isection).second.size() );
  } NCCATCH;
  return 0;
}

unsigned ncrystal_info_customline_nparts( ncrystal_info_t ci, unsigned isection, unsigned iline )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_customline_nparts function is obsolete and should no"
       " longer be used.");
    return static_cast<unsigned>( ncc::extract(ci)->getAllCustomSections().at(isection).second.at(iline).size() );
  } NCCATCH;
  return 0;
}

const char* ncrystal_info_customline_getpart( ncrystal_info_t ci, unsigned isection, unsigned iline, unsigned ipart )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_info_customline_getpart function is obsolete and should no"
       " longer be used.");
    return ncc::extract(ci)->getAllCustomSections().at(isection).second.at(iline).at(ipart).c_str();
  } NCCATCH;
  return "";
}

void ncrystal_register_in_mem_file_data(const char* virtual_filename, const char* cdata)
{
  try {
    std::string s(cdata);
    if ( NC::startswith(s,"ondisk://") ) {
      if ( NC::contains(s,'\n') || NC::contains(s,'\r') )
        NCRYSTAL_THROW(BadInput,"ncrystal_register_in_mem_file_data: newlines not allowed in data starting with 'ondisk://'");
      NC::DataSources::registerVirtualFileAlias( virtual_filename, s.substr(9) );
    } else {
      NC::DataSources::registerInMemoryFileData(virtual_filename,std::string(cdata));
    }
  } NCCATCH;
}

ncrystal_atomdata_t ncrystal_create_atomdata( ncrystal_info_t ci,
                                              unsigned atomdataindex )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_create_atomdata function is obsolete and should no"
       " longer be used.");
    auto& info = ncc::extract(ci);
    NC::AtomIndex aidx{atomdataindex};
    if ( aidx.isInvalid() )
      NCRYSTAL_THROW(BadInput,"ncrystal_create_atomdata: provided atomdataidx is invalid.");
    return ncc::createNewCHandle<ncc::Wrapped_AtomData>( info->atomDataSP(aidx),
                                                         info->displayLabel(aidx) );
  } NCCATCH;
  return {nullptr};
}

ncrystal_atomdata_t ncrystal_create_component_atomdata( ncrystal_info_t nfo,
                                                        unsigned icomponent )
{
  try {
    auto& info = ncc::extract(nfo);
    auto n = info->getComposition().size();
    nc_assert(n>=1);
    if ( ! ( icomponent<n ) )
      NCRYSTAL_THROW(BadInput,"Requested component index is out of bounds");
    const auto& comp = info->getComposition().at(icomponent);
    return ncc::createNewCHandle<ncc::Wrapped_AtomData>( comp.atom.atomDataSP );
  } NCCATCH;
  return {nullptr};
}

void ncrystal_atomdata_getfields( ncrystal_atomdata_t o,
                                  const char** displaylabel,
                                  const char** description,
                                  double* mass, double *incxs,
                                  double* cohsl_fm, double* absxs,
                                  unsigned* ncomponents,
                                  unsigned* zval, unsigned* aval )
{
  try {
    auto& ad = ncc::extract(o);
    *displaylabel = ad.displayLabel().c_str();
    *description = ad.description().c_str();
    auto& data = ad.atomData();
    *mass = data.averageMassAMU().dbl();
    *cohsl_fm = data.coherentScatLenFM();
    *incxs = data.incoherentXS().dbl();
    *absxs = data.captureXS().dbl();
    *zval = data.isElement() ? data.Z() : 0;
    *aval = data.isSingleIsotope() ? data.A() : 0;
    *ncomponents = data.nComponents();
    return;
  } NCCATCH;
  *displaylabel = *description = "";
  *mass = *incxs = *cohsl_fm = *absxs = -99999.0;
  *ncomponents = *zval = *aval = 0;
}

ncrystal_atomdata_t ncrystal_create_atomdata_subcomp( ncrystal_atomdata_t o,
                                                      unsigned icomponent,
                                                      double* fraction )
{
  *fraction = -1.0;
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_create_atomdata_subcomp function is obsolete and should no"
       " longer be used.");
    const auto& comp = ncc::extract(o).atomData().getComponent(icomponent);
    *fraction = comp.fraction;
    return ncc::createNewCHandle<ncc::Wrapped_AtomData>( comp.data );
  } NCCATCH;
  return {nullptr};
}

unsigned ncrystal_info_ncomponents( ncrystal_info_t ci )
{
  try {
    auto n = ncc::extract(ci)->getComposition().size();
    nc_assert( n>0 && n < std::numeric_limits<unsigned>::max() );
    return static_cast<unsigned>(n);
  } NCCATCH;
  return 0;
}

void ncrystal_info_getcomponent( ncrystal_info_t ci, unsigned icomponent,
                                 unsigned* atomdataindex, double* fraction )
{
  try {
    auto& info = ncc::extract(ci);
    auto n = info->getComposition().size();
    nc_assert(n>=1);
    if ( ! ( icomponent<n ) )
      NCRYSTAL_THROW(BadInput,"Requested component index is out of bounds");
    const auto& comp = info->getComposition().at(icomponent);
    //NB: comp will contain invalid atom index on multiphase object!
    *atomdataindex = comp.atom.index.get();
    *fraction = comp.fraction;
    return;
  } NCCATCH;
  *atomdataindex = 999999;
  *fraction = -1.0;
}

ncrystal_atomdata_t ncrystal_create_atomdata_fromdb( unsigned z, unsigned a )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_create_atomdata_fromdb function is obsolete and should no"
       " longer be used.");
    auto opt_atomdatasp = NC::AtomDB::getIsotopeOrNatElem(z,a);
    if ( opt_atomdatasp != nullptr )
      return ncc::createNewCHandle<ncc::Wrapped_AtomData>( std::move(opt_atomdatasp) );
  } NCCATCH;
  return {nullptr};
}

ncrystal_atomdata_t ncrystal_create_atomdata_fromdbstr( const char* name )
{
  unsigned z(0),a(0);
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_create_atomdata_fromdbstr function is obsolete and should no"
       " longer be used.");
    nc_assert(name);
    NC::AtomSymbol symb(name);
    if (symb.isElement()||symb.isIsotope()) {
      z = symb.Z();
      a = symb.A();
    }
    if (z) {
      auto opt_atomdatasp = NC::AtomDB::getIsotopeOrNatElem(z,a);
      if ( opt_atomdatasp != nullptr )
        return ncc::createNewCHandle<ncc::Wrapped_AtomData>( std::move(opt_atomdatasp) );
    }
  } NCCATCH;
  return {nullptr};
}

unsigned ncrystal_atomdatadb_getnentries(void)
{
  try {
    return NC::AtomDB::getAllEntriesCount();
  } NCCATCH;
  return 0;
}

void ncrystal_atomdatadb_getallentries( unsigned* zvals,
                                        unsigned* avals )
{
  try {
    std::vector<std::pair<unsigned,unsigned>> all = NC::AtomDB::getAllEntries();
    nc_assert( static_cast<unsigned>(all.size()) == ncrystal_atomdatadb_getnentries() );
    for ( auto& e : all ) {
      *zvals++ = e.first;
      *avals++ = e.second;
    }
  } NCCATCH;
}


namespace NCRYSTAL_NAMESPACE {

  namespace NCCInterface {
    char * createString(const char * str_begin, const char * str_end)
    {
      //For safety, add extra byte with null char at end (in case this is
      //absent):
      auto nn = std::distance(str_begin,str_end);
      char * cs = new char[nn+1];
      std::memcpy(cs,str_begin,nn);
      cs[nn] = '\0';
      return cs;
    }

    char * createString(const std::string& ss)
    {
      auto nn = ss.size() + 1;
      char * cs = new char[nn];
      std::memcpy(cs,&ss[0],nn);
      return cs;
    }

    void createStringList(const NC::VectS& l, char*** tgt, unsigned* tgtlen)
    {
      if (l.empty()) {
        *tgt = nullptr;
        *tgtlen = 0;
        return;
      }
      nc_assert_always( l.size() < std::numeric_limits<unsigned>::max() );
      unsigned len = static_cast<unsigned>(l.size());
      char ** out = new char*[len]();//NB: all entries initialised to nullptr
      char ** it = out;
      try {
        for ( auto& e : l ) {
          nc_assert(it<(out + len));
          *it = new char[e.size()+1];
          std::memcpy(*it,&e[0],e.size()+1);
          ++it;
        }
      } catch (...) {
        //Avoid leaks if an allocation failed:
        for ( unsigned i = 0; i < len; ++i )
          delete[] out[i];
        delete[] out;
        throw;
      }
      *tgtlen = len;
      *tgt = out;
    }
  }
}

void ncrystal_dealloc_stringlist( unsigned length, char** sl )
{
  if (sl) {
#ifndef NDEBUG
    //if length==0, we must have returned sl=nullptr
    try { nc_assert_always(length>0); } NCCATCH;
#endif
    for (unsigned i = 0; i < length; ++i)
      delete[] const_cast<char*>(sl[i]);
    delete[] sl;
  }
}

void ncrystal_dealloc_string( char* ss )
{
  if (ss)
    delete[] ss;
}


void ncrystal_dump(ncrystal_info_t ci) { try { NC::dump(ncc::extract(ci)); } NCCATCH; }

void ncrystal_dump_verbose(ncrystal_info_t ci, unsigned verbosity_lvl ) {
  try {
    NC::dump(ncc::extract(ci),
             ( verbosity_lvl == 0
               ? NC::DumpVerbosity::DEFAULT
               : ( verbosity_lvl == 1
                   ? NC::DumpVerbosity::VERBOSE1
                   : NC::DumpVerbosity::VERBOSE2 ) ) );
  } NCCATCH;
}

char* ncrystal_dump_tostr(ncrystal_info_t ci , unsigned verbosity_lvl )
{
  try {
    auto dstr = NC::dump_str(ncc::extract(ci),
                             ( verbosity_lvl == 0
                               ? NC::DumpVerbosity::DEFAULT
                               : ( verbosity_lvl == 1
                                   ? NC::DumpVerbosity::VERBOSE1
                                   : NC::DumpVerbosity::VERBOSE2 ) ) );
    return ncc::createString(dstr);
  } NCCATCH;
  return nullptr;
}

void ncrystal_setrandgen( double (*rg)(void) )
{
  try {
    if (rg)
      NC::setDefaultRNGFctForAllThreads(rg);
    else
      NC::clearDefaultRNG();
  } NCCATCH;
}

void ncrystal_setbuiltinrandgen(void)
{
  try {
    NC::setDefaultRNG( NC::createBuiltinRNG() );
  } NCCATCH;
}

void ncrystal_setbuiltinrandgen_withseed64( unsigned long seed_hi,
                                            unsigned long seed_lo )
{
  try {
    NC::setDefaultRNG( NC::createBuiltinRNG( ncc::combineHiLo32( seed_hi,
                                                                 seed_lo ) ) );
  } NCCATCH;
}

void ncrystal_setbuiltinrandgen_withseed(unsigned long seed)
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_setbuiltinrandgen_withseed function is obsolete"
       " and for now simply redirects to"
       " ncrystal_setbuiltinrandgen_withseed64(). Please stop using it"
       " and instead call ncrystal_setbuiltinrandgen_withseed64() directly.");

    NC::setDefaultRNG( NC::createBuiltinRNG( static_cast<uint64_t>(seed) ) );
  } NCCATCH;
}

void ncrystal_setbuiltinrandgen_withstate(const char* state)
{
  try {
    nc_assert_always(state!=nullptr);
    if ( ! NC::stateIsFromBuiltinRNG(NC::RNGStreamState{state}) )
      NCRYSTAL_THROW2(BadInput,"ncrystal_setbuiltinrandgen_withstate got state which is not from NCrystal's builtin RNG: "<<state);
    setDefaultRNG( NC::createBuiltinRNG(NC::RNGStreamState{state}) );
  } NCCATCH;
}

int ncrystal_rngsupportsstatemanip_ofscatter( ncrystal_scatter_t sh )
{
  try {
    auto rng = ncc::extract(sh).rngSO().tryDynCast<NC::RNGStream>();
    return ( rng != nullptr && rng->supportsStateManipulation() ) ? 1 : 0;
  } NCCATCH;
  return 0;
}

char* ncrystal_getrngstate_ofscatter(ncrystal_scatter_t sh)
{
  try {
    auto rng = ncc::extract(sh).rngSO().tryDynCast<NC::RNGStream>();
    if ( rng == nullptr || ! rng->supportsStateManipulation() )
      return nullptr;
    return ncc::createString(rng->getState().get());
  } NCCATCH;
  return nullptr;
}

char* ncrystal_decodecfg_json( const char * cfgstr )
{
  try {
    //obsolete fct:
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_decodecfg_json function is obsolete. Please use the"
       " [\"matcfg\",\"decode\",CFGSTR] JSON query instead.");
    NC::MatCfg cfg(cfgstr);
    return ncc::createString(cfg.toJSONCfg());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_dbg_process( ncrystal_process_t o )
{
  try {
    return ncc::createString(ncc::extractProcess(o).underlying().jsonDescription());
  } NCCATCH;
  return nullptr;
}

char* ncrystal_normalisecfg( const char * cfgstr )
{
  try {
    //obsolete fct:
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_normalisecfg function is obsolete. Please use the"
       " [\"matcfg\",\"normalise\",CFGSTR] JSON query instead.");
    NC::MatCfg cfg(cfgstr);
    return ncc::createString(cfg.toStrCfg());
  } NCCATCH;
  return nullptr;
}

void ncrystal_setrngstate_ofscatter(ncrystal_scatter_t sh,const char* state_raw)
{
  try {
    nc_assert_always(state_raw!=nullptr);
    NC::RNGStreamState state{state_raw};
    auto& sc = ncc::extract(sh);
    if ( NC::stateIsFromBuiltinRNG(state) ) {
      auto rng = NC::createBuiltinRNG(state);
      sc.replaceRNGAndUpdateProducer(rng);
    } else {
      auto rng = sc.rngSO().tryDynCast<NC::RNGStream>();
      if ( rng == nullptr )
        NCRYSTAL_THROW(BadInput,"ncrystal_setrngstate_ofscatter ERROR: scatter has RNG source which is not actually derived from RNGStream.");
      if ( ! rng->supportsStateManipulation() )
        NCRYSTAL_THROW(BadInput,"ncrystal_setrngstate_ofscatter ERROR: scatter has RNG source which does not support state manipulation.");
      rng->setState(state);
      sc.replaceRNGAndUpdateProducer(rng);
    }
  } NCCATCH;
}

char** ncrystal_get_text_data( const char * name )
{
  try {
    //Adding: [contents, uid(as string), datasourcename,  resolvedphyspath]
    auto td = NC::FactImpl::createTextData( name );
    NC::VectS strlist;
    strlist.reserve(5);
    strlist.emplace_back(td->rawData().begin(),std::distance(td->rawData().begin(),td->rawData().end()));
    std::ostringstream suid;
    suid << td->dataUID().value() <<std::endl;
    strlist.emplace_back(suid.str());
    strlist.emplace_back(td->dataSourceName().str());
    strlist.emplace_back(td->dataType());
    if ( td->getLastKnownOnDiskLocation().has_value() )
      strlist.emplace_back( td->getLastKnownOnDiskLocation().value() );
    else
      strlist.emplace_back();
    //convert and return:
    char ** strs;
    unsigned nstrs;
    ncc::createStringList(strlist,&strs,&nstrs);
    nc_assert_always(nstrs==5);
    return strs;
  } NCCATCH;
  return nullptr;
}

void ncrystal_get_file_list( unsigned* nstrs, char*** strs )
{
  //Return list of: ["name", "source", "factname", "priority", "name", ...]
  //(priority is str(integer), "Unable", or "OnlyOnExplicitRequest")
  *nstrs = 0;
  *strs = nullptr;
  try {
    auto fl = NC::DataSources::listAvailableFiles();
    NC::VectS strlist;
    strlist.reserve(4*fl.size());
    for ( auto& e : fl ) {
      strlist.emplace_back(e.name);
      strlist.emplace_back(e.source);
      strlist.emplace_back(e.factName);
      if (!e.priority.canServiceRequest())
        strlist.emplace_back("Unable");
      else if ( e.priority.needsExplicitRequest() )
        strlist.emplace_back("OnlyOnExplicitRequest");
      else
        strlist.emplace_back(std::to_string(e.priority.priority()));
    }
    ncc::createStringList(strlist,strs,nstrs);
  } NCCATCH;
}

void ncrystal_get_plugin_list( unsigned* nstrs,
                               char*** strs )
{
  *nstrs = 0;
  *strs = nullptr;
  try {
    auto plugins = NC::Plugins::loadedPlugins();
    NC::VectS strlist;
    strlist.reserve( 3 * plugins.size() );
    for ( auto& e : plugins ) {
      nc_assert_always( e.pluginType==NC::Plugins::PluginType::Dynamic
                        || e.pluginType==NC::Plugins::PluginType::Builtin);
      std::string ptypestr( e.pluginType==NC::Plugins::PluginType::Dynamic
                            ? "dynamic" : "builtin" );
      strlist.emplace_back(e.pluginName);
      strlist.emplace_back(e.fileName);
      strlist.emplace_back(ptypestr);
    }
    ncc::createStringList(strlist,strs,nstrs);
  } NCCATCH;
}

char* ncrystal_get_file_contents( const char * name )
{
  try {
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_get_file_contents function is obsolete."
       " Please stop using it and use the ncrystal_get_text_data"
       " function instead.");
  } NCCATCH;
  try {
    auto textData = NC::FactImpl::createTextData( name );
    return ncc::createString(textData->rawData().begin(), textData->rawData().end());
  } catch ( NC::Error::FileNotFound& e ) {
    return nullptr;
  } NCCATCH;
  return nullptr;
}


void ncrystal_add_custom_search_dir( const char * dir )
{
  try {
    nc_assert_always(dir);
    NC::DataSources::addCustomSearchDirectory( std::string(dir) );
  } NCCATCH;
}

void ncrystal_remove_all_data_sources(void)
{
  try {
    NC::DataSources::removeAllDataSources();
  } NCCATCH;
}


void ncrystal_remove_custom_search_dirs(void)
{
  try {
    NC::DataSources::removeCustomSearchDirectories();
  } NCCATCH;
}

void ncrystal_enable_abspaths( int b )
{
  try {
    NC::DataSources::enableAbsolutePaths((bool)b);
  } NCCATCH;
}

void ncrystal_enable_relpaths( int b )
{
  try {
    NC::DataSources::enableRelativePaths((bool)b);
  } NCCATCH;
}

void ncrystal_enable_stddatalib( int b, const char * dir )
{
  try {
    NC::Optional<std::string> path;
    if (dir)
      path = std::string(dir);
    NC::DataSources::enableStandardDataLibrary((bool)b,path);
  } NCCATCH;
}

void ncrystal_enable_stdsearchpath( int b )
{
  try {
    NC::DataSources::enableStandardSearchPath((bool)b);
  } NCCATCH;
}

double ncrystal_debyetemp2msd( double debyetemp, double temperature, double mass )
{
  try {
    return NC::debyeIsotropicMSD( NC::DebyeTemperature{debyetemp}, NC::Temperature{temperature}, NC::AtomMass{mass} );
  } NCCATCH;
  return -1.0;
}

double ncrystal_msd2debyetemp( double msd, double temperature, double mass )
{
  try {
    return NC::debyeTempFromIsotropicMSD( msd, NC::Temperature{temperature}, NC::AtomMass{mass} ).dbl();
  } NCCATCH;
  return -1.0;
}

void ncrystal_vdoseval( double vdos_emin, double vdos_emax,
                        unsigned vdos_ndensity, const double* vdos_density,
                        double temperature, double atom_mass_amu,
                        double* msd, double* debye_temp, double* gamma0,
                        double* temp_eff, double* origIntegral )
{
  try {
    *msd = *debye_temp = *gamma0 = *temp_eff = *origIntegral = -1.0;
    NC::VectD density;
    density.reserve(vdos_ndensity);
    for ( auto i : NC::ncrange(vdos_ndensity) )
      density.push_back( vdos_density[i] );
    NC::VectD egrid{ vdos_emin, vdos_emax };
    NC::VDOS::VDOSEval::checkAndStandardiseInput(
                     egrid, density, NC::VDOS::VDOSEval::FinalZero::Append );
    NC::VDOSData vd( NC::PairDD{ egrid.front(), egrid.back() },
                     std::move(density),
                     NC::Temperature{temperature},
                     NC::SigmaBound{1.0},//doesn't matter for VDOSEval
                     NC::AtomMass{atom_mass_amu} );
    NC::VDOS::VDOSEval ve(vd);
    double res_oi = ve.originalIntegral();
    double res_te = ve.calcEffectiveTemperature();
    double res_g0 = ve.calcGamma0();
    double res_msd = ve.getMSD( res_g0 );
    double res_dt = NC::debyeTempFromIsotropicMSD( res_msd,
                                                   NC::Temperature{temperature},
                                                   NC::AtomMass{atom_mass_amu} ).dbl();
    *msd = res_msd;
    *debye_temp = res_dt;
    *gamma0 = res_g0;
    *temp_eff = res_te;
    *origIntegral = res_oi;
  } NCCATCH;
}

char * ncrystal_process_uid( ncrystal_process_t cproc )
{
  try {
    std::ostringstream suid;
    suid << ncc::extractProcess(cproc).underlying().getUniqueID().value;
    return ncc::createString(suid.str());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_info_uid( ncrystal_info_t ci )
{
  try {
    auto& info = ncc::extract(ci);
    std::ostringstream suid;
    suid << info->getUniqueID().value;
    return ncc::createString(suid.str());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_info_underlyinguid( ncrystal_info_t ci )
{
  try {
    std::ostringstream suid;
    suid << ncc::extract(ci)->detail_getUnderlyingUniqueID().value;
    return ncc::createString(suid.str());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_gencfgstr_doc(int mode)
{
  try {
    //obsolete fct:
    static NC::Msg::WarnFirstTime wf;
    wf("The ncrystal_gencfgstr_doc function is obsolete. Please use the"
       " [\"matcfg\",\"doc\",MODE] JSON query instead.");
    std::ostringstream ss;
    switch (mode) {
    case 0: NC::MatCfg::genDoc(ss,NC::MatCfg::GenDocMode::TXT_FULL); break;
    case 1: NC::MatCfg::genDoc(ss,NC::MatCfg::GenDocMode::TXT_SHORT); break;
    case 2: NC::MatCfg::genDoc(ss,NC::MatCfg::GenDocMode::JSON); break;
    default:
      NCRYSTAL_THROW2(BadInput,"Invalid mode " << mode
                      << " passed to ncrystal_gencfgstr_doc (must be 0, 1, or 2)");
    };
    return ncc::createString(ss.str());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_ncmat2json( const char * input )
{
  try {
    NC::optional_shared_obj<const NC::TextData> textData;
    if ( 0 == std::strncmp( input, "NCMAT", 5 ) && std::strchr(input,'\n') ) {
      //Raw data rather than a filename:
      std::string tmp(input);
      NC::RawStrData rsd( std::move(tmp) );
      textData = NC::makeSO<NC::TextData>( rsd, NC::TextData::DataType{ "ncmat" } );
    } else {
      //likely a file name:
      textData = NC::FactImpl::createTextData( input );
    }
    nc_assert_always( textData != nullptr );
    auto data_mut = NC::parseNCMATData( *textData,
                                        true /*doFinalValidation*/ );
    const auto& data = data_mut;
    std::ostringstream ss;
    data.toJSON(ss);
    return ncc::createString(ss.str());
  } NCCATCH;
  return nullptr;
}

char * ncrystal_get_flatcompos( ncrystal_info_t nfo,
                                int prefernatelem,
                                unsigned (*natelemprovider_raw)(unsigned,unsigned*,double*) )
{
  try {
    auto& info = ncc::extract(nfo);
    NC::CompositionUtils::NaturalAbundanceProvider natprov{ nullptr };
    if ( natelemprovider_raw ) {
      natprov = [natelemprovider_raw]( unsigned Z )
      {
        nc_assert_always( Z >= 1 );
        nc_assert_always( Z <= 150 );
        std::vector<std::pair<unsigned,double>> result;
        unsigned bufA[128];
        double bufFrac[128];
        auto nisotopes = natelemprovider_raw( Z, bufA, bufFrac );
        //NB: nisotopes==0 indicates lack of knowledge, which translates to empty results vector
        for ( auto i : NC::ncrange(nisotopes) ) {
          (void)i;
          if ( bufFrac[i] == 0.0 )
            continue;
          if ( bufA[i]<Z || bufA[i]>999 )
            NCRYSTAL_THROW2(CalcError, "Invalid (Z,A) value returned from provided natural abundance source: Z="<<Z<<", A="<<bufA[i]);
          if ( ! ( bufFrac[i]>0.0 && bufFrac[i] <= 1.0 ) )
            NCRYSTAL_THROW2(CalcError, "Invalid composition fraction returned from provided natural abundance source: "<<bufFrac[i] )
          result.emplace_back( bufA[i], bufFrac[i] );
        }
        return result;
      };
    }
    auto bd = NC::CompositionUtils::createFullBreakdown( info->getComposition(), natprov,
                                                         ( prefernatelem
                                                           ? NC::CompositionUtils::PreferNaturalElements
                                                           : NC::CompositionUtils::ForceIsotopes ) );
    return ncc::createString(NC::CompositionUtils::fullBreakdownToJSON(bd));
  } NCCATCH;
  return nullptr;
}

/* Get time in seconds to load the cfg in question (if do_scatter=0 it will only */
/* create Info objects). Caches are cleared as a side effect: */
double ncrystal_benchloadcfg( const char * cfgstr, int do_scat, int repeat )
{
  try {
    NC::clearCaches();
    auto t0 = std::chrono::steady_clock::now();
    for ( int i = 0; i < repeat; ++i ) {
      if ( i > 0 )
        NC::clearCaches();
      if ( do_scat )
        NC::createScatter(cfgstr);
      else
        NC::createInfo(cfgstr);
    }
    auto t1 = std::chrono::steady_clock::now();
    NC::clearCaches();
    double dt = std::chrono::duration_cast<std::chrono::duration<double>>(t1-t0).count();
    return dt / ( repeat ? repeat : 1 );
 } NCCATCH;
  return -1.0;
}

void ncrystal_enable_factory_threadpool( unsigned nthreads )
{
  try {
    NC::FactoryThreadPool::enable( NC::ThreadCount{ nthreads } );
 } NCCATCH;
}

void ncrystal_setmsghandler(void (*handler)(const char*,unsigned))
{
  try {
    if (!handler) {
      NC::setMessageHandler();
    } else {
      static_assert( static_cast<unsigned>(NC::MsgType::Info) == 0, "" );
      static_assert( static_cast<unsigned>(NC::MsgType::Warning) == 1, "" );
      static_assert( static_cast<unsigned>(NC::MsgType::RawOutput) == 2, "" );
      NC::MsgHandlerFct_t fct = [handler]( const char* msg,NC::MsgType mt )
      {
        unsigned mt_int = static_cast<unsigned>(mt);
        nc_assert( mt_int <= 2 );
        handler(msg,mt_int);
      };
      NC::setMessageHandler( std::move(fct) );
    }
  } NCCATCH;
}

namespace NCRYSTAL_NAMESPACE {

  namespace NCCInterface {

    namespace {
      Query jsonQueryDecode( const char * raw )
      {
        if ( raw == nullptr )
          raw = "";
        constexpr char splitchar = static_cast<char>(0x07);
        return StrView(raw).split<Query::nsmall>(splitchar);
      }
    }
  }
}
#include "NCrystal/internal/xstable/NCIsoMacroXSTable.hh"

double * ncrystal_isomacroxstable( const char * cfgstr, const char * options )
{
  try {
    if ( options && options[0] != '\0' )
      NCRYSTAL_THROW2( BadInput,
                       ( "ncrystal_isomacroxstable: no options are supported"
                         " by this NCrystal installation (got \"" )
                       << options << "\")" );
    namespace NCX = NC::XSTable;
    return NCX::createIsoMacroXSTable( NC::MatCfg( cfgstr ),
                                       NCX::IsoMacroXSTableParams() )
      .release().release();
  } NCCATCH;
  return nullptr;
}

char* ncrystal_jsonquery( const char * )
{
  try {
    NCRYSTAL_THROW(LogicError,"The ncrystal_jsonquery function is"
                   " obsolete and should no longer be used.");
  } NCCATCH;
  return nullptr;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    //Runs a query for ncrystal_query, which unlike JSONQuery also handles a
    //leading "noexcept" item:
    std::string runQuery( const Query& query, const QueryArrays& arrays,
                          bool hugeArrays )
    {
      std::ostringstream os;
      Optional<JSONHugeArrayScope> hugescope;
      if ( hugeArrays )
        hugescope.emplace( os );
      if ( query.empty() || query.front() != "noexcept" ) {
        JSONQuery( os, query, arrays );
        if ( hugescope.has_value() )
          hugescope.value().keep();
        return std::move( os ).str();
      }

      //["noexcept",...]: runs the remaining items as a query, giving
      //{"result":<its result>} or, if it fails (also for invalid queries),
      //{"error":{"type":TYPE,"message":MSG}}. An optional first item
      //"warnings_spy", "warnings_collect" or "warnings_quiet" selects whether
      //warnings emitted while running it are printed (spy) and added to the
      //result as "warnings":[...] (spy and collect):
      using WC = Msg::WarningCapture;
      std::size_t i0 = 1;
      Optional<WC::Mode> wcmode;
      if ( query.size() > 1 ) {
        if ( query.at(1) == "warnings_spy" )
          wcmode = WC::Mode::Spy;
        else if ( query.at(1) == "warnings_collect" )
          wcmode = WC::Mode::Collect;
        else if ( query.at(1) == "warnings_quiet" )
          wcmode = WC::Mode::Quiet;
        if ( wcmode.has_value() )
          i0 = 2;
      }
      Optional<WC> wc;
      if ( wcmode.has_value() )
        wc.emplace( wcmode.value() );
      std::string errtype, errmsg;
      os << "{\"result\":";
      try {
        if ( !( query.size() > i0 ) || query.at(i0) == "noexcept" )
          NCRYSTAL_THROW( BadInput, "Invalid JSON query (correct usage:"
                          " [\"noexcept\",KEY,...] or [\"noexcept\",OPT,"
                          "KEY,...] with OPT \"warnings_spy\","
                          " \"warnings_collect\" or \"warnings_quiet\","
                          " and KEY not \"noexcept\")" );
        Query sub;
        for ( std::size_t i = i0; i < query.size(); ++i )
          sub.push_back( query.at(i) );
        JSONQuery( os, sub, arrays );
        if ( hugescope.has_value() )
          hugescope.value().keep();
      } catch ( Error::Exception& e ) {
        errtype = e.getTypeName();
        errmsg = e.what();
      } catch ( std::bad_alloc& ) {
        errtype = "std::bad_alloc";
        errmsg = "memory error";
      } catch ( std::exception& e ) {
        errtype = "std::exception";
        errmsg = e.what();
      }
      if ( !errtype.empty() ) {
        //Discard any partial result:
        os.str( std::string() );
        os << "{\"error\":{\"type\":";
        streamJSON( os, errtype );
        os << ",\"message\":";
        streamJSON( os, errmsg );
        os << '}';
      }
      if ( wcmode.has_value() && wcmode.value() != WC::Mode::Quiet ) {
        os << ",\"warnings\":";
        streamJSON( os, wc.value().warnings() );
      }
      os << '}';
      return std::move( os ).str();
    }
  }
}

char* ncrystal_query( const char* const* items, const size_t* itemsizes,
                      size_t nitems, const double* const* arrays,
                      const size_t* arraysizes, size_t narrays,
                      unsigned flags )
{
  if ( flags & 0x2u ) {
    //Release of a query handle, for cleanup code (never fails, never sets
    //the error state, allocates nothing):
    assert( nitems == 1 && items && itemsizes && items[0] );
    NC::releaseQueryHandleNoThrow( NC::StrView( items[0], itemsizes[0] ) );
    return nullptr;
  }
  char * result = nullptr;
  try {
    if ( nitems && !( items && itemsizes ) )
      NCRYSTAL_THROW(BadInput,"ncrystal_query: items or itemsizes is null");
    if ( narrays && !( arrays && arraysizes ) )
      NCRYSTAL_THROW(BadInput,"ncrystal_query: arrays or arraysizes is null");
    NC::Query query;
    for ( size_t i = 0; i < nitems; ++i ) {
      if ( itemsizes[i] && !items[i] )
        NCRYSTAL_THROW(BadInput,"ncrystal_query: item data is null");
      query.emplace_back( items[i], itemsizes[i] );
    }
    NC::QueryArrays qarrays;
    for ( size_t i = 0; i < narrays; ++i ) {
      if ( arraysizes[i] && !arrays[i] )
        NCRYSTAL_THROW(BadInput,"ncrystal_query: array data is null");
      qarrays.emplace_back( arrays[i], arrays[i] + arraysizes[i] );
    }
    result = ncc::createString( NC::runQuery( query, qarrays,
                                              ( flags & 0x1u ) != 0 ) );
  } NCCATCH;
  return result;
}

namespace NCRYSTAL_NAMESPACE {
  namespace {
    void * structRefinerAlloc( std::size_t nbytes )
    {
      return new(std::nothrow) char[nbytes];
    }

    //Throws the exception named in "<name>\a<message>" (cf.
    //ncrystal_structrefiner_t):
    [[noreturn]] void throwStructRefinerError( StrView s )
    {
      auto i = s.find( '\a' );
      const auto name = s.substr( 0, i ).to_string();
      const auto msg = ( i == StrView::npos ? std::string()
                         : s.substr( i + 1 ).to_string() );
      if ( name == "std::bad_alloc" )
        throw std::bad_alloc();
      if ( name == "BadInput" )
        NCRYSTAL_THROW(BadInput,msg);
      if ( name == "FileNotFound" )
        NCRYSTAL_THROW(FileNotFound,msg);
      if ( name == "CalcError" )
        NCRYSTAL_THROW(CalcError,msg);
      if ( name == "LogicError" )
        NCRYSTAL_THROW(LogicError,msg);
      NCRYSTAL_THROW2(LogicError,"Structure refiner failed with invalid"
                      " error: \""<<s<<"\"");
    }

    StructureRefinerFct wrapCStructRefiner( ncrystal_structrefiner_t fct )
    {
      return [fct]( const RefinableStructure& in, const std::string& options )
      {
        if ( options.find('\a') != options.npos )
          NCRYSTAL_THROW(BadInput,"Invalid structure refiner options");
        VectD indata = encodeRefinableStructure( in );
        indata.insert( indata.begin(), static_cast<double>( indata.size() ) );
        std::string str = options;
        for ( auto& a : in.atoms ) {
          if ( a.label.find('\a') != a.label.npos )
            NCRYSTAL_THROW(BadInput,"Invalid atom label for structure"
                           " refinement");
          str += '\a';
          str += a.label;
        }
        double * outdata = nullptr;
        char * msgs = nullptr;
        fct( indata.data(), str.c_str(), structRefinerAlloc,
             &outdata, &msgs );
        std::unique_ptr<char[]> outdata_owner(reinterpret_cast<char*>(outdata));
        std::unique_ptr<char[]> msgs_owner( msgs );
        if ( !outdata && !msgs )
          throw std::bad_alloc();//(could not even allocate the message)
        StrView msgs_sv( msgs ? msgs : "" );
        if ( !outdata )
          throwStructRefinerError( msgs_sv );
        if ( !( outdata[0] >= 0.0 && outdata[0] < 1e9 ) )
          NCRYSTAL_THROW(BadInput,"Invalid structure refiner output");
        const auto n = static_cast<std::size_t>( outdata[0] );
        VectS warnings;
        if ( !msgs_sv.empty() )
          for ( auto& w : msgs_sv.split( '\a' ) )
            warnings.push_back( w.to_string() );
        return decodeRefinementResult( Span<const double>( outdata + 1,
                                                           outdata + 1 + n ),
                                       std::move( warnings ) );
      };
    }
  }
}

void ncrystal_register_structrefiner( const char* name,
                                      ncrystal_structrefiner_t fct )
{
  try {
    NC::registerStructureRefiner( name,
                                  ( fct ? NC::wrapCStructRefiner( fct )
                                    : NC::StructureRefinerFct() ) );
  } NCCATCH;
}

void ncrystal_create_queryhandle( void* object, char* out )
{
  //out must have room for 32 chars, which is plenty for the id (a decimal
  //counter, so at most 20 digits).
  try {
    if ( !out ) {
      ncc::setError( "ncrystal_create_queryhandle: null out pointer",
                     "BadInput" );
      return;
    }
    out[0] = '\0';
    auto o = ncc::internal( object );
    switch ( ncc::extractObjectTypeID( o ) ) {
    case ncc::Wrapped_Info::object_typeid():
      {
        auto id = NC::createInfoQueryHandle(
                    ncc::forceCastWrapper<ncc::Wrapped_Info>( o ).obj() );
        nc_assert_always( id.size() < 32 );
        std::memcpy( out, id.c_str(), id.size() + 1 );
      }
      break;
    case ncc::Wrapped_Scatter::object_typeid():
    case ncc::Wrapped_Absorption::object_typeid():
    case ncc::Wrapped_AtomData::object_typeid():
      NCRYSTAL_THROW( BadInput, "ncrystal_create_queryhandle: only"
                      " supported for Info objects" );
    default:
      ncc::throwInvalidHandleType( "ncrystal_create_queryhandle" );
    }
  } NCCATCH;
}

void ncrystal_fill_jsonarray( const char* key_raw, double* dst )
{
  try {
    NC::StrView key(key_raw);
    NC::VectD data = NC::getJSONQueryHugeArray(key.to_string());
    if ( !data.empty() )
      std::memcpy(dst,data.data(),sizeof(double)*data.size());
  } NCCATCH;
}

void ncrystal_runmmcsim_stdengine( unsigned, unsigned, const char *,
                                   const char *, const char *, char ** a,
                                   unsigned * b, double ** c, double ** d )
{
  *a = nullptr;
  *b = 0;
  *c = nullptr;
  *d = nullptr;
  try {
    NCRYSTAL_THROW(LogicError,"The ncrystal_runmmcsim_stdengine function is"
                   " obsolete and should no longer be used.");
  } NCCATCH;

}

#include "NCrystal/internal/minimc/NCMMC_Query.hh"
#include "NCrystal/internal/minimc/NCMMC_CBMgr.hh"

char* ncrystal_flexmmcrun( const char * jsonquery,
                           const char * cb_options,
                           unsigned (*cbfct)(const double* const* data,
                                             unsigned long cbtype,
                                             unsigned long n) )
{
  namespace NCMCB = NC::MiniMC::CB;
  char * result = nullptr;
  try {
    auto query = ncc::jsonQueryDecode(jsonquery);
    if ( ! ( query.size()>2 && query.at(0)=="mmc" && query.at(1)=="run" ) ) {
      NCRYSTAL_THROW(BadInput,"ncrystal_flexmmcrun only works with an"
                     " ['mmc','run',...] JSON query");
    }
    auto sv_cboptions = NC::StrView(cb_options?cb_options:"");
    auto cbinput = NCMCB::decodeCBMgrInput( sv_cboptions );

    cbinput.callbackfct
      = [&cbfct]( const NCMCB::DataArea& cbdata )
      -> NCMCB::CallBackFctRV
    {
      //And ensure any exceptions in any worker thread (or outside them) cause
      //no further callbacks to be fired. Including also exceptions/errors
      //occuring from inside the callback function.
      nc_assert( cbdata.size() <= std::numeric_limits<unsigned long>::max() );
      const auto n_neutrons = static_cast<unsigned long>( cbdata.size() );
      //Invoke the user callback:
      unsigned rv = cbfct( cbdata.view_data(),
                           cbdata.basketTypeForCallBack(),
                           n_neutrons );
      constexpr unsigned rvmax
        = static_cast<unsigned>(NCMCB::CallBackFctRV::MAXVALID);
      if ( rv > rvmax )
        NCRYSTAL_THROW2(CalcError,"Invalid return value from callback"
                        <<" function (must be between 0 and "
                        <<rvmax<<"): "<<rv);
      return static_cast<NCMCB::CallBackFctRV>(rv);
    };
    std::ostringstream os;
    NC::JSONHugeArrayScope hugescope( os );
    NC::MiniMC::Query::JSONQuery_flexmmcrun( os, query, cbinput );
    hugescope.keep();
    result = ncc::createString(std::move(os).str());
  } NCCATCH;
  return result;
}

#include "NCrystal/interfaces/NCVersion.hh"

const char * ncrystal_namespace(void)
{
  return NC::getBuildNameSpace();
}
